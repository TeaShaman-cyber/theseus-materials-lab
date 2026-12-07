"""Extract and compile the actual QE integral loop with a synthetic fixture."""
from pathlib import Path
import sys

HEADER = """
module fixture
use iso_fortran_env, only: real64
implicit none
integer, parameter :: dp=real64, ntyp=2, nspin_mag=2
integer :: nat, nat_l, ngm, nh(2), ijtoh(4,4,2)
integer, allocatable :: ityp(:),atomo_l(:),mill(:,:)
real(dp), allocatable :: g(:,:),qmod(:),qmodg(:),ylmk0(:,:),ylmkq(:,:)
real(dp) :: xq(3),tpiba=1.3_dp,tpiba2=1.69_dp,omega=2.1_dp
complex(dp), allocatable :: eigts1(:,:),eigts2(:,:),eigts3(:,:),eigqts(:),vlocq(:,:),veff(:,:)
complex(dp), allocatable :: int1(:,:,:,:,:),int2(:,:,:,:,:),int4(:,:,:,:,:),int5(:,:,:,:,:)
type pseudo
 logical :: tvanp=.true.
end type
type(pseudo) :: upf(2)
type fft
 integer,allocatable :: nl(:)
end type
type(fft) :: dfftp
logical :: lgamma
contains
subroutine setup(n,ng,subset,gamma,projectors)
integer,intent(in)::n,ng,projectors
logical,intent(in)::subset,gamma
integer::i,j,h,t,p
nat=n; ngm=ng; lgamma=gamma
nat_l=n
if(subset) nat_l=max(1,n/2)
nh=projectors
allocate(ityp(n),atomo_l(nat_l),mill(3,ng),g(3,ng),qmod(ng),qmodg(ng),ylmk0(ng,1),ylmkq(ng,1))
allocate(eigts1(ng,n),eigts2(ng,n),eigts3(ng,n),eigqts(n),vlocq(ng,2),veff(ng,2),dfftp%nl(ng))
allocate(int1(4,4,3,n,2),int2(4,4,3,n,n),int4(10,3,3,n,2),int5(10,3,3,n,n))
xq=[0.1_dp,-0.23_dp,0.31_dp]
if(gamma) xq=0
do t=1,2
 p=0
 do i=1,4
  do j=i,4
   p=p+1;ijtoh(i,j,t)=p;ijtoh(j,i,t)=p
  enddo
 enddo
enddo
do j=1,n
 ityp(j)=1+mod(j,2)
 eigqts(j)=exp(cmplx(0._dp,0.19_dp*j,dp))
 do i=1,ng
  eigts1(i,j)=exp(cmplx(0._dp,0.013_dp*i*j,dp))
  eigts2(i,j)=exp(cmplx(0._dp,0.021_dp*i*(j+1),dp))
  eigts3(i,j)=exp(cmplx(0._dp,0.031_dp*i*(j+2),dp))
 enddo
enddo
if(n>=80) ityp(1:48)=1
do i=1,nat_l
 atomo_l(i)=n-i+1
enddo
do i=1,ng
 mill(:,i)=i; dfftp%nl(i)=i
 g(:,i)=[sin(i*0.17_dp),cos(i*0.29_dp),sin(i*0.37_dp)]
 qmodg(i)=sqrt(sum(g(:,i)**2));qmod(i)=sqrt(sum((g(:,i)+xq)**2))
 ylmk0(i,1)=cos(i*0.03_dp);ylmkq(i,1)=sin(i*0.07_dp)
 do j=1,2
  vlocq(i,j)=cmplx(sin(i*0.04_dp*j),cos(i*0.07_dp*j),dp)
  veff(i,j)=cmplx(cos(i*0.05_dp*j),sin(i*0.09_dp*j),dp)
 enddo
enddo
end subroutine
subroutine qvan2(n,ih,jh,nt,qmod,q,ylm)
integer,intent(in)::n,ih,jh,nt
real(dp),intent(in)::qmod(n),ylm(n,1)
complex(dp),intent(out)::q(n)
q=cmplx(cos(qmod*ih)*ylm(:,1),sin(qmod*jh)*nt,dp)
end subroutine
subroutine release()
deallocate(ityp,atomo_l,mill,g,qmod,qmodg,ylmk0,ylmkq,eigts1,eigts2,eigts3,eigqts,vlocq,veff,dfftp%nl)
deallocate(int1,int2,int4,int5)
end subroutine
end module
"""
DECL = """
use fixture
implicit none
integer :: nt,na,nb,ig,nta,ntb,ir,ih,jh,ijh,ipol,jpol,is,na_l,nb_l,i
complex(dp) :: fact,fact1,z9aux(9)
complex(dp),allocatable :: aux1(:),aux35(:,:),sk(:)
complex(dp),allocatable,target :: qgm(:)
complex(dp),pointer :: qgmq(:)
"""
EXTRA = """
integer,parameter :: gemm_gblock=256
integer :: nb_count,ib,gb,ngb,row,gi
integer,allocatable :: nb_atoms(:)
complex(dp),allocatable :: amat(:,:),bmat(:,:),cmat(:,:)
complex(dp) :: skval
"""
INIT = """
allocate(aux1(ngm),aux35(9,128),sk(ngm),qgm(ngm))
if(lgamma) then
 qgmq=>qgm
else
 allocate(qgmq(ngm))
endif
int1=0;int2=0;int4=0;int5=0
"""
END = """
if(.not.lgamma) deallocate(qgmq)
deallocate(qgm,aux1,aux35,sk)
end subroutine
"""
DRIVER = """
program check
use fixture
use omp_lib
use, intrinsic :: ieee_arithmetic
implicit none
integer :: i,rep,n,ng,projectors
logical :: subset,gamma
real(dp) :: a,b,tref,tnew,e(4)
complex(dp),allocatable :: r1(:,:,:,:,:),r2(:,:,:,:,:),r4(:,:,:,:,:),r5(:,:,:,:,:)
do i=1,6
 n=7;ng=257;projectors=3;subset=.false.;gamma=.false.
 select case(i)
 case(1)
 ng=1;gamma=.true.
 case(2)
 ng=129;subset=.true.
 case(3)
 ng=513;gamma=.true.;subset=.true.
 case(4)
 ng=256
 case(5)
 n=80;ng=2049;projectors=1;gamma=.true.
 case(6)
 n=80;ng=49204;projectors=1;gamma=.true.
 end select
 call setup(n,ng,subset,gamma,projectors)
 tref=huge(1._dp);tnew=huge(1._dp)
 do rep=1,3
 a=omp_get_wtime()
 call original()
 b=omp_get_wtime()
 tref=min(tref,b-a)
 r1=int1;r2=int2;r4=int4;r5=int5
 a=omp_get_wtime()
 call candidate()
 b=omp_get_wtime()
 tnew=min(tnew,b-a)
 e=[maxval(abs(int1-r1))/max(1._dp,maxval(abs(r1))), &
    maxval(abs(int2-r2))/max(1._dp,maxval(abs(r2))), &
    maxval(abs(int4-r4))/max(1._dp,maxval(abs(r4))), &
    maxval(abs(int5-r5))/max(1._dp,maxval(abs(r5)))]
 if (.not.all(ieee_is_finite(e)) .or. maxval(e)>1.e-11_dp) then
  print *, 'FAIL',i,e
  stop 1
 endif
 enddo
 write(*,'(A,I0,A,I0,A,I0,A,4ES14.5,A,F12.6,A,F12.6,A,F10.3)') &
   'case=',i,' nat=',n,' ng=',ng,' errors=',e,' original_s=',tref,' candidate_s=',tnew,' ratio=',tref/tnew
 deallocate(r1,r2,r4,r5)
 call release()
enddo
print *, 'ALL NATIVE CONTRACTION CASES PASS'
end program
"""
def extract(path, name, candidate):
    text = Path(path).read_text()
    start = text.index("  fact1 = CMPLX")
    stop = text.index("  call mp_sum(", start)
    return (
        f"subroutine {name}\n" + DECL + (EXTRA if candidate else "")
        + INIT + text[start:stop] + END
    )


if __name__ == "__main__":
    print(HEADER + extract(sys.argv[1], "original", False)
          + extract(sys.argv[2], "candidate", True) + DRIVER)
