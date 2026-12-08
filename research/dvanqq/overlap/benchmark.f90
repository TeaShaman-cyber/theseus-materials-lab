! Synthetic distributed US/PAW-style overlap; not extracted QE implementation.
module overlap_fixture
  use mpi
  use iso_fortran_env, only: real64
  implicit none
  integer, parameter :: dp=real64, qp=selected_real_kind(33)
  complex(dp), parameter :: one=(1._dp,0._dp), zero=(0._dp,0._dp)
contains
  subroutine apply_s(n,v,q,blocks,x,y)
    integer,intent(in)::n,blocks(:)
    complex(dp),intent(in)::v(:,:),q(:,:),x(:,:)
    complex(dp),intent(out)::y(:,:)
    complex(dp),allocatable::c(:,:),b(:,:),qb(:,:),cb(:,:),bb(:,:)
    integer::r,m,i,k,j,d,ierr
    r=size(v,2);m=size(x,2)
    allocate(c(r,m),b(r,m))
    call zgemm('C','N',r,m,n,one,v,size(v,1),x,size(x,1),zero,c,r)
    call MPI_Allreduce(MPI_IN_PLACE,c,r*m,MPI_DOUBLE_COMPLEX,MPI_SUM,MPI_COMM_WORLD,ierr)
    i=1
    do k=1,size(blocks)
      d=blocks(k);j=i+d-1
      allocate(qb(d,d),cb(d,m),bb(d,m))
      qb=q(i:j,i:j);cb=c(i:j,:)
      call zgemm('N','N',d,m,d,one,qb,d,cb,d,zero,bb,d)
      b(i:j,:)=bb
      deallocate(qb,cb,bb)
      i=j+1
    enddo
    y=x
    call zgemm('N','N',n,m,r,one,v,size(v,1),b,r,one,y,size(y,1))
  end subroutine

  subroutine project(n,left,right,x,y,adjoint)
    integer,intent(in)::n
    complex(dp),intent(in)::left(:,:),right(:,:),x(:,:)
    complex(dp),intent(out)::y(:,:)
    character,intent(in)::adjoint
    complex(dp),allocatable::c(:,:)
    integer::k,m,ierr
    k=size(right,2);m=size(x,2)
    allocate(c(k,m))
    call zgemm(adjoint,'N',k,m,n,one,right,size(right,1),x,size(x,1),zero,c,k)
    call MPI_Allreduce(MPI_IN_PLACE,c,k*m,MPI_DOUBLE_COMPLEX,MPI_SUM,MPI_COMM_WORLD,ierr)
    y=zero
    call zgemm('N','N',n,m,k,one,left,size(left,1),c,k,zero,y,size(y,1))
  end subroutine

  ! Probe the numerical semantics, not just the MPI datatype extent.
  subroutine quad_sum(x)
    complex(qp),intent(inout)::x(:)
    complex(qp),allocatable::gathered(:,:)
    integer::nproc,ierr,bytes,j
    call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
    bytes=size(x)*storage_size(x(1))/8
    allocate(gathered(size(x),nproc))
    call MPI_Allgather(x,bytes,MPI_BYTE,gathered,bytes,MPI_BYTE,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,10,ierr)
    x=0
    do j=1,nproc
      x=x+gathered(:,j)
    enddo
  end subroutine

  subroutine quad_canary()
    integer::rank,nproc,ierr,j
    complex(qp)::x(2),native(2),expected(2)
    real(qp)::eps
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
    eps=2._qp**(-100)
    x(1)=cmplx(1._qp+eps,real(rank+1,qp),qp)
    x(2)=cmplx(-real(rank+1,qp),-eps,qp)
    expected=0
    do j=1,nproc
      expected(1)=expected(1)+cmplx(1._qp+eps,real(j,qp),qp)
      expected(2)=expected(2)+cmplx(-real(j,qp),-eps,qp)
    enddo
    native=x
    call MPI_Allreduce(MPI_IN_PLACE,native,2,MPI_COMPLEX32,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(rank==0) then
      print *, 'NATIVE_QUAD_SUM_MATCH=',all(native==expected),' ierr=',ierr
      print *, 'native=',native,' expected=',expected
    endif
    call quad_sum(x)
    if(any(x/=expected)) call MPI_Abort(MPI_COMM_WORLD,9,ierr)
    if(rank==0) print *, 'QUAD_GATHER_SUM_PASS'
  end subroutine

  ! Independent binary128 scalar/vector reference on one lane. No BLAS,
  ! no W construction, no reused FP64 overlaps or intermediate products.
  subroutine sq(n,v,q,blocks,x,y)
    integer,intent(in)::n,blocks(:)
    complex(dp),intent(in)::v(:,:),q(:,:)
    complex(qp),intent(in)::x(:)
    complex(qp),intent(out)::y(:)
    complex(qp),allocatable::c(:),b(:)
    integer::r,j,i,k,ierr
    r=size(v,2)
    allocate(c(r),b(r))
    do j=1,r
      c(j)=dot_product(cmplx(v(1:n,j),kind=qp),x(1:n))
    enddo
    call quad_sum(c)
    i=1
    do k=1,size(blocks)
      do j=i,i+blocks(k)-1
        b(j)=sum(cmplx(q(j,i:i+blocks(k)-1),kind=qp)*c(i:i+blocks(k)-1))
      enddo
      i=i+blocks(k)
    enddo
    y=0
    do j=1,n
      y(j)=x(j)+sum(cmplx(v(j,:),kind=qp)*b)
    enddo
  end subroutine

  subroutine witness(n,v,q,blocks,e,h,ref)
    integer,intent(in)::n,blocks(:)
    complex(dp),intent(in)::v(:,:),q(:,:),e(:,:),h(:)
    complex(qp),intent(out)::ref(:)
    complex(qp),allocatable::sh(:),p(:),t(:)
    integer::j,k,ierr
    k=size(e,2)
    allocate(sh(size(h)),p(k),t(size(h)))
    call sq(n,v,q,blocks,cmplx(h,kind=qp),sh)
    do j=1,k
      p(j)=dot_product(cmplx(e(1:n,j),kind=qp),sh(1:n))
    enddo
    call quad_sum(p)
    t=0
    do j=1,n
      t(j)=sum(cmplx(e(j,:),kind=qp)*p)
    enddo
    call sq(n,v,q,blocks,t,ref)
  end subroutine

  function globalmax(x) result(y)
    real(dp),intent(in)::x
    real(dp)::y
    integer::ierr
    call MPI_Allreduce(x,y,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
  end function

  subroutine run_case(n,k,m,blocks,reps,mutant)
    integer,intent(in)::n,k,m,blocks(:),reps
    logical,intent(in)::mutant
    complex(dp),allocatable::v(:,:),q(:,:),e(:,:),h(:,:),sh(:,:),w(:,:),tmp(:,:), &
         ref(:,:),left(:,:),both(:,:)
    complex(qp),allocatable::oracle(:)
    real(dp)::setup,ts(3),t0,elapsed,scale,err(3),normq,phi,denom,margin
    integer::r,ld,i,j,b,start,rank,nproc,ierr,rep,variant,sample
    character::trans
    r=sum(blocks);ld=n+3
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
    allocate(v(ld,r),q(r,r),e(ld,k),h(ld,m),sh(ld,m),w(ld,k),tmp(ld,m), &
         ref(ld,m),left(ld,m),both(ld,m),oracle(ld))
    v=zero;e=zero;h=zero;q=zero
    denom=sqrt(real(n*nproc,dp))
    do j=1,r
      do i=1,n
        phi=real(i+rank*n,dp)*real(j+13,dp)*0.017_dp
        v(i,j)=cmplx(sin(phi),cos(phi*1.173_dp),dp)*0.4_dp/denom
      enddo
    enddo
    do j=1,k
      do i=1,n
        phi=real(i+rank*n,dp)*real(j+37,dp)*0.013_dp
        e(i,j)=cmplx(cos(phi),sin(phi*0.973_dp),dp)/denom
      enddo
    enddo
    do j=1,m
      do i=1,n
        phi=real(i+rank*n,dp)*real(j+91,dp)*0.019_dp
        h(i,j)=cmplx(sin(phi*1.119_dp),cos(phi),dp)/denom
      enddo
    enddo
    start=1
    do b=1,size(blocks)
      do j=start,start+blocks(b)-1
        do i=start,start+blocks(b)-1
          q(i,j)=cmplx(0.01_dp/real(blocks(b),dp),0._dp,dp)
          if(i==j) q(i,j)=q(i,j)+0.2_dp
        enddo
      enddo
      start=start+blocks(b)
    enddo
    call apply_s(n,v,q,blocks,h,sh) ! common first Sh, excluded from timers
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    t0=MPI_Wtime()
    call apply_s(n,v,q,blocks,e,w)
    setup=globalmax(MPI_Wtime()-t0)
    trans='C'
    if(mutant) trans='T'
    ts=huge(1._dp)
    do rep=1,reps
      ! Rotate order to reduce systematic warm/cache bias.
      do sample=1,3
        variant=1+mod(sample+rep-2,3)
        call MPI_Barrier(MPI_COMM_WORLD,ierr)
        t0=MPI_Wtime()
        select case(variant)
        case(1)
          call project(n,e,e,sh,tmp,'C')
          call apply_s(n,v,q,blocks,tmp,ref)
        case(2)
          call project(n,w,e,sh,left,trans)
        case(3)
          call project(n,w,w,h,both,'C')
        end select
        elapsed=globalmax(MPI_Wtime()-t0)
        ts(variant)=min(ts(variant),elapsed)
      enddo
    enddo
    scale=globalmax(maxval(abs(ref)))
    err(1)=globalmax(maxval(abs(left-ref)))/max(scale,tiny(scale))
    err(2)=globalmax(maxval(abs(both-ref)))/max(scale,tiny(scale))
    if (rank==0) print '(A,4(I0,1X),A,2ES14.5)', 'dims n/k/m/r=',n,k,m,r,' differential=',err(1:2)
    if(.not.all(err(1:2)<=1.e-11_dp)) then
      if(rank==0) print *, 'ORACLE_REJECT'
      call MPI_Finalize(ierr)
      stop 1
    endif
    if(any(left(n+1:ld,:)/=zero).or.any(both(n+1:ld,:)/=zero)) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    ! Entire local row vector for the middle active lane, reduced across ranks.
    j=1+(m-1)/2
    call witness(n,v,q,blocks,e,h(:,j),oracle)
    normq=globalmax(real(maxval(abs(oracle)),dp))
    err(1)=globalmax(real(maxval(abs(cmplx(ref(:,j),kind=qp)-oracle)),dp))/max(normq,tiny(normq))
    err(2)=globalmax(real(maxval(abs(cmplx(left(:,j),kind=qp)-oracle)),dp))/max(normq,tiny(normq))
    err(3)=globalmax(real(maxval(abs(cmplx(both(:,j),kind=qp)-oracle)),dp))/max(normq,tiny(normq))
    if(rank==0) print '(A,3ES14.5)', 'FP128 relative max error baseline/left/both=',err
    if(.not.all(err<=1.e-11_dp)) call MPI_Abort(MPI_COMM_WORLD,4,ierr)
    if(rank==0) then
      print '(A,F12.6,A,3F12.6)', 'setup W seconds=',setup,' best call seconds=',ts
      print '(A,2F12.6)', 'amortized over 35 calls left/both=',ts(1)/(ts(2:3)+setup/35)
      print '(A,I0)', 'additional W bytes/rank=',16_8*ld*k
      margin=ts(1)-ts(2)
      if(margin>0) print '(A,F12.6)', 'left break-even calls=',setup/margin
    endif
    ! Negative control: cache must not survive a change in E. Only small case.
    if(n==257) then
      e(:,1)=2*e(:,1)
      call project(n,e,e,sh,tmp,'C')
      call apply_s(n,v,q,blocks,tmp,ref)
      call project(n,w,e,sh,left,'C')
      scale=globalmax(maxval(abs(ref)))
      if(globalmax(maxval(abs(ref-left)))<=1.e-8_dp*scale) call MPI_Abort(MPI_COMM_WORLD,5,ierr)
      if(rank==0) print *, 'STALE_BASIS_REJECT'
    endif
  end subroutine
end module

program main
  use overlap_fixture
  implicit none
  integer::ierr,rank,nbytes,j,blocks(80)
  character(32)::arg
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Type_size(MPI_COMPLEX32,nbytes,ierr)
  if(nbytes/=32.or.storage_size(cmplx(0._qp,0._qp,qp))/=256.or.digits(0._qp)/=113.or.radix(0._qp)/=2) &
    call MPI_Abort(MPI_COMM_WORLD,8,ierr)
  call get_command_argument(1,arg)
  call quad_canary()
  call run_case(257,12,5,[8,8,8,8],3,trim(arg)=='wrong-adjoint')
  if(trim(arg)=='small') then
    call MPI_Finalize(ierr)
    stop
  endif
  call run_case(2049,64,32,[(8,j=1,16)],3,.false.)
  blocks(1:32)=18;blocks(33:80)=8
  call run_case(8193,240,64,blocks,3,.false.)
  call run_case(17400,240,240,blocks,3,.false.)
  if(rank==0) print *, 'ALL OVERLAP CASES PASS'
  call MPI_Finalize(ierr)
end program
