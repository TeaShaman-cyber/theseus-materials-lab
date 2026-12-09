"""Hash-pinned CPU-only prototype, reusing already computed S*evq."""
import difflib
import hashlib
import sys

HASHES = {
    "ch_psi_all": "f6025394d6314dc0a427caf168daee9dccf631c0171323313aa68dfdebcf53a8",
    "response_kernels": "468a08edc84d3e8fa7541f73ab4da457640205f2e5066a8056c100e50e5bc4c4",
    "print_clock_ph": "292725a5fc528eb4e2fc5d111866cef7e3ba48826f6bbbc3cd5ef3ea427392e1",
}


def once(s, a, b):
    if s.count(a) != 1:
        raise ValueError(f"source anchor changed: {a}")
    return s.replace(a, b, 1)


def ch_transform(s):
    s = once(s, "SUBROUTINE ch_psi_all (n, h, ah, e, ik, m)", """MODULE ch_psi_basis_mod
CONTAINS
SUBROUTINE ch_psi_all_impl (n, h, ah, e, ik, m, basis_w, basis_b)""")
    s = once(s, "  !   local variables", """  COMPLEX(DP), OPTIONAL, CONTIGUOUS, INTENT(IN) :: basis_w(:,:), basis_b(:,:)
  !   local variables""")
    anchor = """    !$acc end host_data
    !$acc host_data use_device(hpsi, ps, evq)
    IF (noncolin) THEN"""
    s = once(s, anchor, """    !$acc end host_data
#if !defined(_OPENACC) && !defined(__CUDA)
    IF (PRESENT(basis_w) .AND. PRESENT(basis_b)) THEN
       ! Same reduced coefficients ps=alpha*E^H*Sh. Preserve the active
       ! beta-overlap side effect via B*ps, where B=V^H*E.
       IF (SIZE(basis_w,2)/=k .OR. SIZE(basis_b,2)/=k) &
          CALL errore('ch_psi_all','invalid cached basis extent',1)
       CALL start_clock('ovlp_apply')
       CALL myzgemm('N','N',n,m,k,(1.d0,0.d0),basis_w, &
                    npwx,ps,nbnd,(0.d0,0.d0),spsi,npwx)
       CALL myzgemm('N','N',nkb,m,k,(1.d0,0.d0),basis_b, &
                    nkb,ps,nbnd,(0.d0,0.d0),becp%k, nkb)
       DO ibnd=1,m
          DO ig=1,n
             ah(ig,ibnd)=ah(ig,ibnd)+spsi(ig,ibnd)
          ENDDO
       ENDDO
       CALL stop_clock('ovlp_apply')
       DEALLOCATE(ps)
       CALL stop_clock('ch_psi_all_k')
       RETURN
    ENDIF
#endif
    !$acc host_data use_device(hpsi, ps, evq)
    IF (noncolin) THEN""")
    s = once(s, "END SUBROUTINE ch_psi_all\n", """END SUBROUTINE ch_psi_all_impl
END MODULE ch_psi_basis_mod

! Preserve the original external ABI for all other callers.
SUBROUTINE ch_psi_all (n, h, ah, e, ik, m)
  USE kinds, ONLY : DP
  USE wvfct, ONLY : npwx
  USE noncollin_module, ONLY : npol
  USE ch_psi_basis_mod, ONLY : ch_psi_all_impl
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n,m,ik
  REAL(DP), INTENT(IN) :: e(m)
  COMPLEX(DP), INTENT(IN) :: h(npwx*npol,m)
  COMPLEX(DP), INTENT(OUT) :: ah(npwx*npol,m)
  CALL ch_psi_all_impl(n,h,ah,e,ik,m)
END SUBROUTINE ch_psi_all
""")
    return s


def response_transform(s):
    end = s.index("END SUBROUTINE sternheimer_kernel\n")
    first, rest = s[:end], s[end:]
    first = once(first, "   USE uspp,                  ONLY : vkb", """   USE uspp,                  ONLY : vkb, nkb, okvan
   USE becmod,                ONLY : becp
   USE mp_bands,              ONLY : inter_bgrp_comm, intra_bgrp_comm
   USE mp,                    ONLY : mp_size, mp_min
   USE realus,                ONLY : real_space
   USE control_flags,         ONLY : gamma_only
   USE xc_lib,                ONLY : exx_is_active
   USE control_lr,            ONLY : alpha_pv
   USE ch_psi_basis_mod,      ONLY : ch_psi_all_impl
   USE klist,                 ONLY : lgauss, ltetra
   USE io_global,             ONLY : ionode""")
    first = once(first, "   EXTERNAL ch_psi_all, cg_psi", """   COMPLEX(DP), ALLOCATABLE :: basis_w(:,:), basis_b(:,:)
   INTEGER :: cache_enabled
   EXTERNAL ch_psi_all, cg_psi""")
    first = once(first, "         CALL orthogonalize(dvpsi, evq, ikmk, ikmkmq, dpsi, npwq, .FALSE.)", """         CALL orthogonalize(dvpsi, evq, ikmk, ikmkmq, dpsi, npwq, .FALSE.)
         ! Capture the prepared basis before the initial guess overwrites dpsi.
         CALL prepare_overlap_cache(nbnd_occ(ikq), nbnd_occ(ikk), dpsi, &
                                    basis_w, basis_b, cache_enabled)""")
    old = """         CALL cgsolve_all(ch_psi_all, cg_psi, et(1, ikmk), dvpsi, dpsi, h_diag, &
            npwx, npwq, thresh, ik, num_iter, conv_root, anorm, nbnd_occ(ikk), npol)"""
    first = once(first, old, """         IF (cache_enabled==1) THEN
            CALL cgsolve_all(ch_psi_cached, cg_psi, et(1, ikmk), dvpsi, dpsi, h_diag, &
               npwx, npwq, thresh, ik, num_iter, conv_root, anorm, nbnd_occ(ikk), npol)
            DEALLOCATE(basis_w,basis_b)
         ELSE
"""+old+"""
         ENDIF""")
    first += """CONTAINS
   SUBROUTINE prepare_overlap_cache(cache_k, occupied_k, initial_basis, basis_w, basis_b, cache_enabled)
      INTEGER, INTENT(IN) :: cache_k, occupied_k
      COMPLEX(DP), INTENT(IN) :: initial_basis(:,:)
      COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: basis_w(:,:), basis_b(:,:)
      INTEGER, INTENT(OUT) :: cache_enabled
      ! At this exact boundary, for a collinear insulating Gamma-q
      ! calculation (not gamma-only storage), dpsi contains S*evq
      ! and becp contains V^H*evq. Both are about to be overwritten.
      cache_enabled=0
#if !defined(_OPENACC) && !defined(__CUDA)
      IF (.NOT.cdfpt .AND. lgamma .AND. .NOT.gamma_only .AND. .NOT.noncolin .AND. npol==1 .AND. &
          .NOT.real_space .AND. .NOT.lda_plus_u .AND. .NOT.exx_is_active() .AND. &
          .NOT.time_reversed .AND. .NOT.lgauss .AND. .NOT.ltetra .AND. okvan .AND. &
          nkb>0 .AND. alpha_pv/=0.d0 .AND. cache_k>0 .AND. &
          cache_k==occupied_k .AND. mp_size(inter_bgrp_comm)==1) THEN
         IF (ALLOCATED(becp%k)) THEN
            IF (SIZE(becp%k,1)==nkb .AND. SIZE(becp%k,2)>=cache_k .AND. &
                16_8*(INT(npwx,8)+INT(nkb,8))*cache_k<=134217728_8) cache_enabled=1
         ENDIF
      ENDIF
      ! The branch must be collective even if local leading dimensions differ.
      CALL mp_min(cache_enabled,intra_bgrp_comm)
      IF (cache_enabled==1) THEN
         CALL start_clock('ovlp_setup')
         ALLOCATE(basis_w(npwx,cache_k),basis_b(nkb,cache_k))
         basis_w = initial_basis(:,1:cache_k)
         basis_b = becp%k(:,1:cache_k)
         CALL stop_clock('ovlp_setup')
         IF (ionode) WRITE(stdout,*) 'QE_OVERLAP_CACHE prepared',cache_k
      ENDIF
#endif
   END SUBROUTINE prepare_overlap_cache

   SUBROUTINE ch_psi_cached(n,h,ah,e,ik,m)
      INTEGER, INTENT(IN) :: n,ik,m
      REAL(DP), INTENT(IN) :: e(m)
      COMPLEX(DP), INTENT(IN) :: h(npwx*npol,m)
      COMPLEX(DP), INTENT(OUT) :: ah(npwx*npol,m)
      CALL ch_psi_all_impl(n,h,ah,e,ik,m,basis_w,basis_b)
   END SUBROUTINE ch_psi_cached
"""
    return first + rest


def transform(name, s):
    if hashlib.sha256(s.encode()).hexdigest() != HASHES[name]:
        raise ValueError(f"unexpected source hash: {name}")
    if name == "print_clock_ph":
        return once(s, "  call print_clock ('ch_psi_calbec')",
                    "  call print_clock ('ch_psi_calbec')\n"
                    "  call print_clock ('ovlp_setup')\n"
                    "  call print_clock ('ovlp_apply')")
    return ch_transform(s) if name == "ch_psi_all" else response_transform(s)


def main(args, stream):
    """Read one named, hash-pinned source from stdin, not a caller path."""
    if len(args) != 1 or args[0] not in HASHES:
        raise ValueError("expected one known source name")
    name = args[0]
    directory = "PHonon/PH" if name == "print_clock_ph" else "LR_Modules"
    path = f"{directory}/{name}.f90"
    old = stream.read()
    print("".join(difflib.unified_diff(
        old.splitlines(keepends=True), transform(name, old).splitlines(keepends=True),
        "a/"+path, "b/"+path)), end="")


if __name__ == "__main__":
    main(sys.argv[1:], sys.stdin)
