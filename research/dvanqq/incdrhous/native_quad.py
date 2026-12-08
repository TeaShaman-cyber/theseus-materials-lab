"""Reuse exact original/patch contraction and add independent sampled binary128 oracle."""
from make_patch import NEW, OLD
from native import END, HEADER, MIDDLE


def once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"fixture anchor mismatch: {old}")
    return text.replace(old, new)


def generate():
    h = once(HEADER, "use iso_fortran_env, only: real64", "use iso_fortran_env, only: real64, real128")
    h = once(h, "integer, parameter :: dp=real64", """integer, parameter :: dp=real64, qp=real128
integer :: ii,kk,jj,rr,cc,nr,nc,quad_samples
complex(qp) :: quad_sum,term
real(qp) :: magnitude,quad_error,quad_max""")
    h = once(h, "do c=1,5", "if(digits(0._qp)/=113.or.radix(0._qp)/=2) stop 8\ndo c=1,6")
    h = once(h, " end select", " case(6)\n npwq=33;nbnd=8;nbnd_occ=5\n end select")
    h = once(h, " t0=huge", """ if(c==6) then
  ! Equal paired wavefunctions, opposite weights; leave a small nonzero residue.
  do j=2,nbnd,2
   evq(:,j)=evq(:,j-1)
   ps1(:,j)=-ps1(:,j-1)
  enddo
  ps1(:,nbnd)=ps1(:,nbnd)+cmplx(2._dp**(-40),0._dp,dp)
 endif
 t0=huge""")
    oracle = """
 ! Evaluate both results against an independent scalar sum of the actual
 ! FP64 operands in binary128. Normalize by sum of magnitudes, not a
 ! potentially cancelled result. This is a sampled numerical screen.
 quad_samples=0;quad_max=0._qp
 nr=min(npwq,7);nc=min(nbnd_occ(ikk),7)
 do cc=1,nc
  kk=1+(cc-1)*(nbnd_occ(ikk)-1)/max(1,nc-1)
  do rr=1,nr
   ii=1+(rr-1)*(npwq-1)/max(1,nr-1)
   quad_sum=(0._qp,0._qp);magnitude=0._qp
   do jj=1,nbnd
    term=cmplx(evq(ii,jj),kind=qp)*cmplx(ps1(kk,jj),kind=qp)
    quad_sum=quad_sum+term
    magnitude=magnitude+abs(term)
   enddo
   quad_error=max(abs(cmplx(ref(ii,kk),kind=qp)-quad_sum), &
                  abs(cmplx(dpsi(ii,kk),kind=qp)-quad_sum))/max(magnitude,tiny(1._qp))
   if(.not.(quad_error<=1.e-12_qp)) stop 7
   quad_max=max(quad_max,quad_error);quad_samples=quad_samples+1
  enddo
 enddo
 write(*,'(A,I0,A,I0,A,ES13.5)') 'QUAD_ORACLE PASS case=',c,' samples=',quad_samples,' max=',quad_max
"""
    e = once(END, " deallocate(evq,ps1,dpsi,ref)", oracle+" deallocate(evq,ps1,dpsi,ref)")
    return h+OLD+MIDDLE+NEW+e


if __name__ == "__main__":
    print(generate())
