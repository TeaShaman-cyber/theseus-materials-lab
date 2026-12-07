"""Generate a second, incremental QE patch against the exact v1 source."""
import difflib
import hashlib
import sys
from pathlib import Path

V1_SHA = "7b80eb8e94eadb48b1233db0923e9d8bb6a336f1037c8a647cdfcc9b63c7f486"
EXTRA = """  integer, parameter :: projector_group = GROUP_SIZE
  integer :: npairs, pair0, pair, active, p, col
  integer, allocatable :: pair_i(:), pair_j(:)
  complex(DP), allocatable :: qcache0(:,:), qcacheq(:,:)
  complex(DP) :: phase_nb
"""


def transform(old, group=4):
    if not 1 <= group <= 16:
        raise ValueError("group outside supported range 1..16")
    if hashlib.sha256(old.encode()).hexdigest() != V1_SHA:
        raise ValueError("unexpected v1 source hash")
    new = old.replace("  complex(DP) :: skval\n", "  complex(DP) :: skval\n" + EXTRA.replace("GROUP_SIZE", str(group)), 1)
    start = new.index("        allocate(amat(")
    stop = new.index("        deallocate(amat,bmat,cmat,nb_atoms)", start)
    body = new[start:stop]
    pack_a = body[body.index("                 !$omp parallel do default(shared) private(na_l"):body.index("                 !$omp parallel do default(shared) private(ib")]
    scatter = body[body.index("              do ib = 1, nb_count\n                 nb = nb_atoms(ib)"):body.index("              ! Keep the separate effective-potential")]
    scatter = scatter.replace("cmat(row+1:row+9,ib)", "cmat(row+1:row+9,(p-1)*nb_count+ib)")
    effective = body[body.index("              ! Keep the separate effective-potential"):]
    effective = effective.replace("aux1(ig) = qgm(ig)", "aux1(ig) = qcache0(ig,p)")
    # The final two enddo statements belonged to ih/jh; replace with p/pair0.
    assert effective.endswith("           enddo\n        enddo\n")
    replacement = """        npairs = nh(ntb)*(nh(ntb)+1)/2
        allocate(pair_i(npairs),pair_j(npairs))
        pair = 0
        do ih = 1, nh(ntb)
           do jh = ih, nh(ntb)
              pair = pair+1
              pair_i(pair) = ih
              pair_j(pair) = jh
           enddo
        enddo
        allocate(amat(max(1,9*nat_l),gemm_gblock),bmat(gemm_gblock,nb_count*projector_group))
        allocate(cmat(max(1,9*nat_l),nb_count*projector_group))
        allocate(qcache0(ngm,projector_group),qcacheq(ngm,projector_group))
        do pair0 = 1, npairs, projector_group
           active = min(projector_group,npairs-pair0+1)
           do p = 1, active
              pair = pair0+p-1
              ih = pair_i(pair)
              jh = pair_j(pair)
              call qvan2(ngm,ih,jh,ntb,qmodg,qcache0(:,p),ylmk0)
              if (lgamma) then
                 qcacheq(:,p) = qcache0(:,p)
              else
                 call qvan2(ngm,ih,jh,ntb,qmod,qcacheq(:,p),ylmkq)
              endif
           enddo
           cmat = (0._dp, 0._dp)
           do gb = 1, ngm, gemm_gblock
              ngb = min(gemm_gblock,ngm-gb+1)
""" + pack_a + """              !$omp parallel do default(shared) private(ib,nb,i,gi,p,col,phase_nb)
              do ib = 1, nb_count
                 nb = nb_atoms(ib)
                 do i = 1, ngb
                    gi = gb+i-1
                    phase_nb = eigts1(mill(1,gi),nb)*eigts2(mill(2,gi),nb)*eigts3(mill(3,gi),nb)
                    do p = 1, active
                       col = (p-1)*nb_count+ib
                       bmat(i,col) = qcacheq(gi,p)*phase_nb
                    enddo
                 enddo
              enddo
              !$omp end parallel do
              if (nat_l > 0 .and. nb_count > 0) then
                 call zgemm('N','N',9*nat_l,nb_count*active,ngb,(1._dp,0._dp), &
                            amat,size(amat,1),bmat,size(bmat,1),(1._dp,0._dp),cmat,size(cmat,1))
              endif
           enddo
           do p = 1, active
              pair = pair0+p-1
              ih = pair_i(pair)
              jh = pair_j(pair)
              ijh = ijtoh(ih,jh,ntb)
""" + scatter + effective + """        deallocate(qcache0,qcacheq,pair_i,pair_j)
"""
    new = new[:start] + replacement + new[stop:]
    if any(len(line) > 132 for line in new.splitlines() if line not in old.splitlines()):
        raise ValueError("line length exceeds Fortran limit")
    return new


if __name__ == "__main__":
    old = Path(sys.argv[1]).read_text()
    new = transform(old)
    print("".join(difflib.unified_diff(old.splitlines(keepends=True), new.splitlines(keepends=True),
                "a/PHonon/PH/dvanqq.f90", "b/PHonon/PH/dvanqq.f90")), end="")
