"""Generate experimental QE develop patch from the exact pinned dvanqq source."""
import difflib
import hashlib
import pathlib
import sys

SHA = "8477583c05c7ca974723d1b2ea2603ae69befd7a2e433c940793761a33281458"
source = pathlib.Path(sys.argv[1]).read_bytes()
if hashlib.sha256(source).hexdigest() != SHA:
    raise SystemExit("unexpected upstream source hash")
old = source.decode()
new = old.replace("  ! counters\n", """  ! counters
  integer, parameter :: gemm_gblock = 256
  integer :: nb_count, ib, gb, ngb, row, gi
  integer, allocatable :: nb_atoms(:)
  complex(DP), allocatable :: amat(:,:), bmat(:,:), cmat(:,:)
  complex(DP) :: skval, phase_nb
""", 1)
new = new.replace("  allocate (sk  (  ngm))\n", "", 1)
new = new.replace("  deallocate (sk)\n", "", 1)
start = new.index("              do nb = 1, nat\n", new.index("NB: for this integral"))
end = new.index("                    do is = 1, nspin_mag\n", start)
new = new[:start] + """              ! Accumulate all atom pairs for this projector pair in BLAS-3.
              ! Tile G to keep workspace bounded independently of ngm.
              cmat = (0._dp, 0._dp)
              do gb = 1, ngm, gemm_gblock
                 ngb = min(gemm_gblock, ngm-gb+1)
                 !$omp parallel do default(shared) private(na_l,na,nta,row,i,gi,skval)
                 do na_l = 1, nat_l
                    na = na_l
                    if (nat_l < nat) na = atomo_l(na_l)
                    nta = ityp(na)
                    row = 9*(na_l-1)
                    do i = 1, ngb
                       gi = gb+i-1
                       skval = vlocq(gi,nta) * eigts1(mill(1,gi),na) &
                                              * eigts2(mill(2,gi),na) &
                                              * eigts3(mill(3,gi),na)
                       amat(row+1:row+3,i) = conjg(skval) * (g(1:3,gi)+xq(1:3))
                       amat(row+4:row+6,i) = amat(row+1,i) * (g(1:3,gi)+xq(1:3))
                       amat(row+7:row+8,i) = amat(row+2,i) * (g(2:3,gi)+xq(2:3))
                       amat(row+9,i) = amat(row+3,i) * (g(3,gi)+xq(3))
                    enddo
                 enddo
                 !$omp end parallel do
                 !$omp parallel do default(shared) private(ib,nb,i,gi,phase_nb)
                 do ib = 1, nb_count
                    nb = nb_atoms(ib)
                    do i = 1, ngb
                       gi = gb+i-1
                       bmat(i,ib) = qgmq(gi) * eigts1(mill(1,gi),nb) &
                                             * eigts2(mill(2,gi),nb) &
                                             * eigts3(mill(3,gi),nb)
                    enddo
                 enddo
                 !$omp end parallel do
                 if (nat_l > 0 .and. nb_count > 0) then
                    call zgemm('N','N',9*nat_l,nb_count,ngb,(1._dp,0._dp), &
                               amat,size(amat,1),bmat,size(bmat,1),(1._dp,0._dp),cmat,size(cmat,1))
                 endif
              enddo
              do ib = 1, nb_count
                 nb = nb_atoms(ib)
                 do na_l = 1, nat_l
                    na = na_l
                    if (nat_l < nat) na = atomo_l(na_l)
                    row = 9*(na_l-1)
                    fact = eigqts(na)*conjg(eigqts(nb))
                    z9aux = cmat(row+1:row+9,ib)
                    z9aux(4:9) = conjg(fact)*tpiba2*omega*z9aux(4:9)
                    int2(ih,jh,1:3,na,nb) = conjg(z9aux(1:3))*fact*fact1
                    z9aux(1:3) = z9aux(4:6)
                    z9aux(4) = z9aux(2)
                    z9aux(5:6) = z9aux(7:8)
                    z9aux(7) = z9aux(3)
                    z9aux(8) = z9aux(6)
                    call zcopy(9,z9aux(1),1,int5(ijh,1,1,na,nb),size(int5,1))
                 enddo
              enddo
              ! Keep the separate effective-potential contraction unchanged.
              do nb = 1, nat
                 if (ityp(nb) == ntb) then
                    do ig = 1, ngm
                       aux1(ig) = qgm(ig) * eigts1(mill(1,ig),nb) &
                                          * eigts2(mill(2,ig),nb) &
                                          * eigts3(mill(3,ig),nb)
                    enddo
""" + new[end:]
marker = "     if (upf(ntb)%tvanp ) then\n        do ih"
assert new.count(marker) == 1
new = new.replace(marker, """     if (upf(ntb)%tvanp ) then
        nb_atoms = pack([(nb,nb=1,nat)],ityp(1:nat)==ntb)
        nb_count = size(nb_atoms)
        allocate(amat(max(1,9*nat_l),gemm_gblock),bmat(gemm_gblock,nb_count))
        allocate(cmat(max(1,9*nat_l),nb_count))
        do ih""")
marker = "        do ih = 1, nh (ntb)\n           do jh = ih + 1"
assert new.count(marker) == 1
new = new.replace(marker, """        deallocate(amat,bmat,cmat,nb_atoms)
        do ih = 1, nh (ntb)
           do jh = ih + 1""")
# sk was used only in the replaced contraction. Keep declarations coherent.
new = new.replace("aux3 (:), aux5 (:), aux35(:,:), veff (:,:), sk(:)", "aux3 (:), aux5 (:), aux35(:,:), veff (:,:)")
new = new.replace("skval, phase_nb", "skval").replace("private(ib,nb,i,gi,phase_nb)", "private(ib,nb,i,gi)")
assert "allocate (sk" not in new and "deallocate (sk" not in new
assert all(len(x) <= 132 for x in new.splitlines() if x not in old.splitlines())
print("".join(difflib.unified_diff(old.splitlines(keepends=True), new.splitlines(keepends=True),
                                "a/PHonon/PH/dvanqq.f90", "b/PHonon/PH/dvanqq.f90")), end="")
