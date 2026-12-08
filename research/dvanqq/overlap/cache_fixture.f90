! Test the actual extracted helper with controlled QE state and collective vote.
! This is not a real MPI run; full_regression.sh separately checks actual QE.
program cache_fixture
  implicit none
  integer, parameter :: DP=kind(1.d0), stdout=6
  type beta
     complex(DP), allocatable :: k(:,:)
  end type
  type(beta) :: becp
  logical :: lgamma, gamma_only, noncolin, real_space, lda_plus_u, exx
  logical :: time_reversed, lgauss, ltetra, okvan, ionode, cdfpt
  integer :: npol, nkb, npwx, inter_bgrp_comm, intra_bgrp_comm
  integer :: group_count, remote_vote, votes, starts, stops, local_expected
  integer :: i, enabled, k, occ, expected
  real(DP) :: alpha_pv
  complex(DP) :: input(4,2)
  complex(DP), allocatable :: w(:,:), b(:,:)
  input=cmplx(2.d0,3.d0,DP)
  inter_bgrp_comm=1
  intra_bgrp_comm=2
  do i=0,22
     lgamma=.true.; gamma_only=.false.; noncolin=.false.
     real_space=.false.; lda_plus_u=.false.; exx=.false.
     time_reversed=.false.; lgauss=.false.; ltetra=.false.
     okvan=.true.; ionode=.false.; cdfpt=.false.
     npol=1; nkb=3; npwx=4; alpha_pv=1.d0
     group_count=1; remote_vote=1; votes=0; starts=0; stops=0
     k=2; occ=2
     if(allocated(becp%k)) deallocate(becp%k)
     allocate(becp%k(3,2))
     becp%k=cmplx(5.d0,7.d0,DP)
     select case(i)
     case(1); lgamma=.false.
     case(2); gamma_only=.true.
     case(3); noncolin=.true.
     case(4); npol=2
     case(5); real_space=.true.
     case(6); lda_plus_u=.true.
     case(7); exx=.true.
     case(8); time_reversed=.true.
     case(9); lgauss=.true.
     case(10); ltetra=.true.
     case(11); okvan=.false.
     case(12); nkb=0
     case(13); alpha_pv=0.d0
     case(14); k=0
     case(15); occ=1
     case(16); group_count=2
     case(17); deallocate(becp%k)
     case(18); nkb=2
     case(19); deallocate(becp%k); allocate(becp%k(3,1))
     case(20); npwx=4194304
     case(21); remote_vote=0
     case(22); cdfpt=.true.
     end select
     local_expected=0
     if(i==0.or.i==21) local_expected=1
     expected=local_expected*remote_vote
#if defined(_OPENACC) || defined(__CUDA)
     expected=0
#endif
     call prepare_overlap_cache(k,occ,input,w,b,enabled)
     if(enabled/=expected) stop 1
     if(allocated(w).neqv.(expected==1)) stop 2
     if(allocated(b).neqv.(expected==1)) stop 3
     if(starts/=expected.or.stops/=expected) stop 4
#if !defined(_OPENACC) && !defined(__CUDA)
     if(votes/=1) stop 5
#else
     if(votes/=0) stop 6
#endif
     if(expected==1) then
        if(any(w/=input).or.any(b/=becp%k)) stop 7
        deallocate(w,b)
     endif
  enddo
  print *, 'CACHE CONTRACT PASS 23 cases'
contains
  logical function exx_is_active()
    exx_is_active=exx
  end function
  integer function mp_size(comm)
    integer, intent(in) :: comm
    if(comm/=inter_bgrp_comm) stop 8
    mp_size=group_count
  end function
  subroutine mp_min(v,comm)
    integer, intent(inout) :: v
    integer, intent(in) :: comm
    if(comm/=intra_bgrp_comm.or.v/=local_expected) stop 9
    votes=votes+1
    v=min(v,remote_vote)
  end subroutine
  subroutine start_clock(name)
    character(*), intent(in) :: name
    if(name/='ovlp_setup') stop 10
    starts=starts+1
  end subroutine
  subroutine stop_clock(name)
    character(*), intent(in) :: name
    if(name/='ovlp_setup') stop 11
    stops=stops+1
  end subroutine
#include "prepare.inc"
end program
