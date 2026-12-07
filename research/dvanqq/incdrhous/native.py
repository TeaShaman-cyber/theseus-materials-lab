"""Build a native fixture from the actual old/new Fortran contraction."""
from make_patch import NEW, OLD

HEADER = """
program check
use iso_fortran_env, only: real64
use omp_lib
implicit none
integer, parameter :: dp=real64
integer :: npwq,nbnd,nbnd_occ(1),ikk,ibnd,jbnd,i,j,c,rep,ld
real(dp) :: wgt,weight=1._dp,omega=2._dp,t,t0,t1,err
complex(dp),allocatable :: evq(:,:),ps1(:,:),dpsi(:,:),ref(:,:)
ikk=1
do c=1,5
 select case(c)
 case(1)
 npwq=0;nbnd=4;nbnd_occ=3
 case(2)
 npwq=17;nbnd=7;nbnd_occ=0
 case(3)
 npwq=17;nbnd=7;nbnd_occ=3
 case(4)
 npwq=128;nbnd=17;nbnd_occ=17
 case(5)
 npwq=17400;nbnd=240;nbnd_occ=240
 end select
 ld=npwq+5
 allocate(evq(ld,nbnd),ps1(nbnd,nbnd),dpsi(ld,nbnd),ref(ld,nbnd))
 do j=1,nbnd
  do i=1,ld
   evq(i,j)=cmplx(sin(i*0.13_dp+j*0.31_dp),cos(i*0.17_dp-j*0.11_dp),dp)
  enddo
  do i=1,nbnd
   ps1(i,j)=cmplx(sin(i*0.37_dp+j*0.29_dp),cos(i*0.23_dp-j*0.41_dp),dp)
  enddo
 enddo
 t0=huge(1._dp);t1=t0
 do rep=1,3
 t=omp_get_wtime()
"""
MIDDLE = """
  enddo
 t0=min(t0,omp_get_wtime()-t)
 ref=dpsi
 t=omp_get_wtime()
"""
END = """
  enddo
 t1=min(t1,omp_get_wtime()-t)
 err=maxval(abs(ref-dpsi))/max(1._dp,maxval(abs(ref)))
 if (.not.(err<=1.e-12_dp)) stop 1
 if(any(dpsi(npwq+1:,:)/=(0._dp,0._dp))) stop 2
 if(any(dpsi(:,nbnd_occ(ikk)+1:)/=(0._dp,0._dp))) stop 3
 enddo
 write(*,'(A,I0,A,I0,A,I0,A,ES13.5,A,F12.6,A,F12.6,A,F10.3)') &
   'case=',c,' npwq=',npwq,' bands=',nbnd,' err=',err,' old=',t0,' new=',t1,' ratio=',t0/max(t1,1.e-12_dp)
 deallocate(evq,ps1,dpsi,ref)
enddo
print *, 'ALL INCDRHOUS CASES PASS'
end program
"""
if __name__ == "__main__":
    print(HEADER + OLD + MIDDLE + NEW + END)
