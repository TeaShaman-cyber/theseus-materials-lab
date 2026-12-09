! Independent sampled reference for the four local tensors.
! Prepared qvan2 stub outputs are treated as point FP64 inputs.
! All phase products, monomials, contractions and output scales
! are evaluated in binary128, outside benchmark timing.
subroutine quad_check(case_id)
  use iso_fortran_env, only: real128
  integer, intent(in) :: case_id
  integer, parameter :: qp=real128
  integer :: nb,na,t,ih,jh,p,l,j,k,s,ig,ii,jj,nb_end,na_end
  integer :: count
  real(qp) :: coord(3),monomial,mag,maxerr
  complex(qp) :: accum,term,phase_a,phase_b,factor,scale0
  complex(dp),allocatable :: q0(:),qq(:)
  if(digits(0._qp)/=113.or.radix(0._qp)/=2) stop 8
  allocate(q0(ngm),qq(ngm))
  maxerr=0._qp
  count=0
  do nb_end=1,2
    nb=1+(nb_end-1)*(nat-1)
    if(nb_end==2.and.nat==1) cycle
    t=ityp(nb)
    ih=1
    jh=nh(t)
    p=ijtoh(ih,jh,t)
    call qvan2(ngm,ih,jh,t,qmodg,omega,q0,ylmk0)
    if(lgamma) then
      qq=q0
    else
      call qvan2(ngm,ih,jh,t,qmod,omega,qq,ylmkq)
    endif
    do s=1,nspin_mag
      do l=1,2
        do j=1,3
          do k=1,3
            if(l==1.and.k/=1) cycle
            accum=0;mag=0
            do ig=1,ngm
              phase_b=cmplx(eigts1(mill(1,ig),nb),kind=qp)* &
                      cmplx(eigts2(mill(2,ig),nb),kind=qp)* &
                      cmplx(eigts3(mill(3,ig),nb),kind=qp)
              coord=real(g(:,ig),qp)
              monomial=coord(j)
              if(l==2) monomial=monomial*coord(k)
              term=conjg(cmplx(veff(dfftp%nl(ig),s),kind=qp))* &
                   cmplx(q0(ig),kind=qp)*phase_b*monomial
              accum=accum+term
              mag=mag+abs(term)
            enddo
            if(l==1) then
              scale0=cmplx(0._qp,real(tpiba,qp)*real(omega,qp),qp)
              call observe(int1(ih,jh,j,nb,s),r1(ih,jh,j,nb,s), &
                           scale0*conjg(accum),abs(scale0)*mag,maxerr,count)
            else
              scale0=-real(tpiba2,qp)*real(omega,qp)
              call observe(int4(p,j,k,nb,s),r4(p,j,k,nb,s), &
                           scale0*accum,abs(scale0)*mag,maxerr,count)
            endif
          enddo
        enddo
      enddo
    enddo
    do na_end=1,2
      if(nat_l==0) exit
      if(na_end==2.and.nat_l==1) cycle
      ii=1+(na_end-1)*(nat_l-1)
      na=ii
      if(nat_l<nat) na=atomo_l(ii)
      factor=cmplx(eigqts(na),kind=qp)*conjg(cmplx(eigqts(nb),kind=qp))
      do l=1,2
        do j=1,3
          do k=1,3
            if(l==1.and.k/=1) cycle
            accum=0;mag=0
            do ig=1,ngm
              phase_a=cmplx(eigts1(mill(1,ig),na),kind=qp)* &
                      cmplx(eigts2(mill(2,ig),na),kind=qp)* &
                      cmplx(eigts3(mill(3,ig),na),kind=qp)
              phase_b=cmplx(eigts1(mill(1,ig),nb),kind=qp)* &
                      cmplx(eigts2(mill(2,ig),nb),kind=qp)* &
                      cmplx(eigts3(mill(3,ig),nb),kind=qp)
              coord=real(g(:,ig),qp)+real(xq,qp)
              monomial=coord(j)
              if(l==2) monomial=monomial*coord(k)
              term=conjg(cmplx(vlocq(ig,ityp(na)),kind=qp)*phase_a)* &
                   cmplx(qq(ig),kind=qp)*phase_b*monomial
              accum=accum+term
              mag=mag+abs(term)
            enddo
            if(l==1) then
              scale0=factor*cmplx(0._qp,-real(tpiba,qp)*real(omega,qp),qp)
              call observe(int2(ih,jh,j,na,nb),r2(ih,jh,j,na,nb), &
                           scale0*conjg(accum),abs(scale0)*mag,maxerr,count)
            else
              scale0=conjg(factor)*real(tpiba2,qp)*real(omega,qp)
              call observe(int5(p,j,k,na,nb),r5(p,j,k,na,nb), &
                           scale0*accum,abs(scale0)*mag,maxerr,count)
            endif
          enddo
        enddo
      enddo
    enddo
  enddo
  if(count<=0) stop 8
  write(*,'(A,I0,A,I0,A,ES13.5)') 'QUAD_ORACLE PASS case=',case_id,' samples=',count,' max=',maxerr
end subroutine

subroutine observe(a,b,expected,magnitude,maxerr,count)
  use iso_fortran_env, only: real128
  integer, parameter :: qp=real128
  complex(dp), intent(in) :: a,b
  complex(qp), intent(in) :: expected
  real(qp), intent(in) :: magnitude
  real(qp), intent(inout) :: maxerr
  integer, intent(inout) :: count
  real(qp) :: error
  error=max(abs(cmplx(a,kind=qp)-expected),abs(cmplx(b,kind=qp)-expected))/max(magnitude,tiny(1._qp))
  if(.not.(error<=1.e-11_qp)) then
    print *, 'QUAD_ORACLE FAIL',count,error
    stop 7
  endif
  maxerr=max(maxerr,error)
  count=count+1
end subroutine
