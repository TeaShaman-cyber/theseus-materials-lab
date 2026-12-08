"""Generate native comparison from the exact pinned Pulay contraction."""
import hashlib
import sys
from pathlib import Path

SHA = "92775e30842e7326647901ad4a7399846f44dad450b16be7198dfaffd90e2d08"
BEGIN = "  ! Use pre-computed qgm and compute structure factors on-the-fly"
END = "  !     convert aux to real space"
DECL = """
  integer, parameter :: gt=256, tt=32
  integer :: ne, t, j, lane, nlane, gb, ngb, gi, k
  integer :: entries(tt), atoms(tt)
  complex(dp), allocatable :: smat(:,:), zmat(:,:), wmat(:,:), result(:,:)
  complex(dp) :: coeff(3)
  logical, allocatable :: active(:,:)
"""
# Both variants reuse identical coefficient packing and S tiles. Dense
# computes all three W columns by GEMM; hybrid retains the sparse update.
SETUP = """
  nlane=nspin_mag*npe
  allocate(smat(gt,tt),zmat(tt,nlane),wmat(tt,3*nlane),result(gt,3*nlane),active(tt,nlane))
  ne=0
  do ientry=1,n_entries
    nt=ijh_map(1,ientry)
    do na=1,nat
      if (ityp(na)/=nt) cycle
      ne=ne+1
      entries(ne)=ientry
      atoms(ne)=na
      if (ne==tt) then
        call contract_block()
        ne=0
      endif
    enddo
  enddo
  if (ne>0) call contract_block()
  deallocate(smat,zmat,wmat,result,active)
"""
PREP = """
  subroutine contract_block()
    integer :: na,nt,ijh,mu,ipert,mode,is
    do t=1,ne
      nt=ijh_map(1,entries(t))
      ijh=ijh_map(2,entries(t))
      na=atoms(t)
      mu=3*(na-1)
      do ipert=1,npe
        mode=mode0+ipert
        u1=u(mu+1,mode);u2=u(mu+2,mode);u3=u(mu+3,mode)
        do is=1,nspin_mag
          lane=(ipert-1)*nspin_mag+is
          zsum=dbecsum(ijh,na,is,ipert)
          active(t,lane)=abs(u1)+abs(u2)+abs(u3)>=1.e-12_dp
          coeff=(0._dp,0._dp)
          if (active(t,lane)) then
            zsum=zsum+(alphasum(ijh,1,na,is)*u1+alphasum(ijh,2,na,is)*u2+alphasum(ijh,3,na,is)*u3)
            coeff=(fact*becsum(ijh,na,is))*[u1,u2,u3]
          endif
          zmat(t,lane)=zsum
          wmat(t,3*lane-2:3*lane)=coeff
          if(okpaw) becsumort(ijh,na,is,mode)=zsum
        enddo
      enddo
    enddo
    do gb=1,ngm,gt
      ngb=min(gt,ngm-gb+1)
      do t=1,ne
        na=atoms(t)
        do j=1,ngb
          gi=gb+j-1
          smat(j,t)=eigts1(mill(1,gi),na)*eigts2(mill(2,gi),na)*eigts3(mill(3,gi),na)*eigqts(na)*qgm_all(gi,entries(t))
        enddo
      enddo
      call zgemm('N','N',ngb,nlane,ne,(1._dp,0._dp),smat,gt,zmat,tt,(1._dp,0._dp),aux(gb,1,1),ngm)
"""
DENSE = """
      call zgemm('N','N',ngb,3*nlane,ne,(1._dp,0._dp),smat,gt,wmat,tt,(0._dp,0._dp),result,gt)
      do ipert=1,npe
        do is=1,nspin_mag
          lane=(ipert-1)*nspin_mag+is
          do j=1,ngb
            gi=gb+j-1
            aux(gi,is,ipert)=aux(gi,is,ipert)+qpg(1,gi)*result(j,3*lane-2) &
              +qpg(2,gi)*result(j,3*lane-1)+qpg(3,gi)*result(j,3*lane)
          enddo
        enddo
      enddo
"""
SPARSE = """
      do ipert=1,npe
        do is=1,nspin_mag
          lane=(ipert-1)*nspin_mag+is
          do t=1,ne
            if (.not.active(t,lane)) cycle
            do j=1,ngb
              gi=gb+j-1
              aux(gi,is,ipert)=aux(gi,is,ipert)+smat(j,t)*(qpg(1,gi)*wmat(t,3*lane-2) &
                +qpg(2,gi)*wmat(t,3*lane-1)+qpg(3,gi)*wmat(t,3*lane))
            enddo
          enddo
        enddo
      enddo
"""
TAIL = """
    enddo
  end subroutine contract_block
"""
HEADER = """
module fixture
use iso_fortran_env, only: real64
use omp_lib, only: omp_get_wtime
implicit none
integer,parameter::dp=real64
integer::ngm,nat,n_entries,nspin_mag,npe,mode0,nhm
logical::okpaw
integer,allocatable::ityp(:),ijh_map(:,:),mill(:,:)
real(dp),allocatable::qpg(:,:)
real(dp)::tpiba=1.3_dp
complex(dp),allocatable::u(:,:),qgm_all(:,:),eigts1(:,:),eigts2(:,:),eigts3(:,:),eigqts(:)
complex(dp),allocatable::dbecsum(:,:,:,:),alphasum(:,:,:,:),becsum(:,:,:),becsumort(:,:,:,:),aux(:,:,:)
contains
subroutine start_clock(name)
character(*)::name
if(len(name)==0) stop 9
end subroutine
"""
COMMON = """
integer::ientry,nt,ijh,na,mu,ig,ipert,is,mode
complex(dp)::fact,zsum,bb,u1,u2,u3,fact_alpha_bb
complex(dp),allocatable::sk(:),alpha_array(:)
fact=cmplx(0._dp,-tpiba,dp)
aux=(0._dp,0._dp)
"""
DRIVER = """
end module
program bench
use fixture
implicit none
integer::c,i,j,k,l,p,rep,nt,offset,ntypes,nh(3),pairs,which
real(dp)::timing(6),start,err,errpaw,density
complex(dp),allocatable::ref(:,:,:),pawref(:,:,:,:)
complex(dp),parameter::sentinel=cmplx(11._dp,13._dp,dp)
do c=1,8
  nat=5;ngm=257;nh=[3,2,1];npe=3;nspin_mag=2;density=0.25_dp
  if(c>=3) then
    nat=80;ngm=2049;nh=[18,18,8];npe=8;nspin_mag=1;density=0.02_dp
  endif
  if(c==4) density=0.25_dp
  if(c==5) density=1._dp
  if(c==6) then
    ngm=8193;density=0.02_dp
  endif
  if(c>=7) then
    ngm=8193;density=1._dp
  endif
  if(c==2) density=0._dp
  okpaw=mod(c,2)==1
  mode0=2
  n_entries=sum(nh*(nh+1)/2);nhm=maxval(nh);pairs=nhm*(nhm+1)/2
  allocate(ityp(nat),ijh_map(2,n_entries),mill(3,ngm),qpg(3,ngm))
  allocate(u(3*nat,mode0+npe),qgm_all(ngm,n_entries),eigts1(ngm,nat),eigts2(ngm,nat),eigts3(ngm,nat),eigqts(nat))
  allocate(dbecsum(pairs,nat,nspin_mag,npe),alphasum(pairs,3,nat,nspin_mag),becsum(pairs,nat,nspin_mag))
  allocate(becsumort(pairs,nat,nspin_mag,npe+mode0),aux(ngm,nspin_mag,npe),ref(ngm,nspin_mag,npe))
  allocate(pawref(pairs,nat,nspin_mag,npe+mode0))
  do i=1,nat
    ityp(i)=1+mod(i-1,3)
    if(nat==80) then
      ityp(i)=3
      if(i<=12) ityp(i)=1
      if(i>12.and.i<=32) ityp(i)=2
    endif
    eigqts(i)=cmplx(cos(i*.07_dp),sin(i*.07_dp),dp)
  enddo
  offset=0
  do nt=1,3
    do i=1,nh(nt)*(nh(nt)+1)/2
      offset=offset+1;ijh_map(:,offset)=[nt,i]
    enddo
  enddo
  do i=1,ngm
    mill(:,i)=i
    qpg(:,i)=[sin(i*.01_dp),cos(i*.013_dp),sin(i*.017_dp)]
    do j=1,nat
      eigts1(i,j)=cmplx(cos(i*j*.0007_dp),sin(i*j*.0007_dp),dp)
      eigts2(i,j)=cmplx(cos(i*j*.0009_dp),sin(i*j*.0009_dp),dp)
      eigts3(i,j)=cmplx(cos(i*j*.0011_dp),sin(i*j*.0011_dp),dp)
    enddo
    do j=1,n_entries
      qgm_all(i,j)=cmplx(sin(i*.001_dp+j*.07_dp),cos(i*.003_dp-j*.02_dp),dp)*.03_dp
    enddo
  enddo
  u=0
  do p=1,npe
    do j=1,nat
      if(real(mod(j*43+p*31,101),dp)/101._dp<density) then
        do k=1,3
          u(3*j-3+k,mode0+p)=cmplx(sin(j*.3_dp+k),cos(p*.2_dp+k),dp)*.02_dp
        enddo
      endif
    enddo
  enddo
  ! deterministic signed/complex coefficients, including zeros
  do k=1,nspin_mag
    do j=1,nat
      do i=1,pairs
        becsum(i,j,k)=cmplx(sin(i*.17_dp+j),cos(i*.27_dp-k),dp)*.07_dp
        do l=1,3
          alphasum(i,l,j,k)=cmplx(sin(i*.03_dp+l+j),cos(i*.04_dp+l*k),dp)*.05_dp
        enddo
        do p=1,npe
          dbecsum(i,j,k,p)=cmplx(sin(i*.02_dp+j+p),cos(i*.06_dp-j*p),dp)*.01_dp
        enddo
      enddo
    enddo
  enddo
  if(c==8) then
    ! Cancellation stress: opposite-sign adjacent projector pairs.
    ! Identical Q columns; opposite dbecsum. Displacement term zero.
    u=0
    do j=2,n_entries
      if (ijh_map(1,j)==ijh_map(1,j-1).and.mod(ijh_map(2,j),2)==0) then
        qgm_all(:,j)=qgm_all(:,j-1)
        dbecsum(ijh_map(2,j),:,:,:)= -dbecsum(ijh_map(2,j)-1,:,:,:)
      endif
    enddo
    do j=1,nat
      nt=ityp(j)
      offset=nh(nt)*(nh(nt)+1)/2
      if(mod(offset,2)==1) dbecsum(offset,j,:,:)=0
    enddo
  endif
  timing=huge(1._dp)
  do rep=1,2
    do which=1,6
      becsumort=sentinel
      start=omp_get_wtime()
      select case(which)
      case(1)
        call original()
      case(2)
        call dense()
      case(3)
        call sparse()
      case(4)
        call cached()
      case(5)
        call fused()
      case(6)
        call factored()
      end select
      timing(which)=min(timing(which),omp_get_wtime()-start)
      if(rep==1) call certify(c,which)
      if(which==1) then
        ref=aux;pawref=becsumort
      else
        err=maxval(abs(aux-ref))/max(1._dp,maxval(abs(ref)))
        errpaw=maxval(abs(becsumort-pawref))
        if(.not.(err<=1.e-11_dp.and.errpaw<=1.e-14_dp)) then
          print *, 'FAIL',c,which,err,errpaw
          stop 1
        endif
      endif
    enddo
  enddo
  write(*,'(A,I0,A,I0,A,I0,A,F5.2,A,L1,A,6(F12.6,1X),A,5(F9.3,1X),A,ES12.4)') &
    'case=',c,' nat=',nat,' ngm=',ngm,' density=',density,' PAW=',okpaw,' seconds=',timing, &
    ' ratios=',timing(1)/timing(2:6),' err=',err
  deallocate(ityp,ijh_map,mill,qpg,u,qgm_all,eigts1,eigts2,eigts3,eigqts,dbecsum,alphasum,becsum,becsumort,aux,ref,pawref)
enddo
print *, 'ALL PULAY CASES PASS'
end program
"""


def main():
    raw = Path(sys.argv[1]).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("unexpected upstream source")
    source = raw.decode()
    original = source[source.index(BEGIN):source.index(END)]
    print(HEADER)
    print("subroutine original()" + COMMON + "allocate(sk(ngm),alpha_array(ngm))\n" + original + "\nend subroutine")
    for name, body in (("dense", DENSE), ("sparse", SPARSE)):
        common = COMMON.replace("fact=cmplx", DECL + "\nfact=cmplx")
        print(f"subroutine {name}()" + common + SETUP + "\ncontains\n" + PREP + body + TAIL + "\nend subroutine")
    print(Path(__file__).with_name("cached.inc").read_text(), end="")
    print(Path(__file__).with_name("fused.inc").read_text(), end="")
    print(Path(__file__).with_name("factored.inc").read_text(), end="")
    print(Path(__file__).with_name("oracle.inc").read_text(), end="")
    print(DRIVER)


if __name__ == "__main__":
    main()
