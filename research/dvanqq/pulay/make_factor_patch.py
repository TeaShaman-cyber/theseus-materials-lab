"""Transfer the tested atom-local GEMM kernel into pinned QE source."""
import difflib
import hashlib
import sys
from pathlib import Path

from make_cached_patch import transform as cached
from native_compare import BEGIN, END

SHA = "960e55f78dc725dca2d242dbf084db04a7105c982b02e94af7f59d17deb9856b"


def checked_source(raw):
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("unexpected upstream source")
    return raw.decode()


def once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"source anchor changed: {old}")
    return text.replace(old, new)


def transform(old):
    body = Path(__file__).with_name("factored.inc").read_text()
    body = body[body.index("nlane=npe*nspin_mag"):body.rindex("end subroutine")]
    body = once(body, "if(any(ijh_map(1,first:last)/=nt)) stop 8",
                "if(any(ijh_map(1,first:last)/=nt)) &\n    call errore('addusddens_pulay','noncontiguous species projectors',1)")
    body = once(body, "  call zgemm('N','N',ngm,ncol,np,",
                "  if(ngm>0.and.ncol>0) &\n    call zgemm('N','N',ngm,ncol,np,")
    new = (old[:old.index(BEGIN)] +
           "  ! Factor the common phase outside the atom-local projector sum.\n"
           "  call start_clock('compute_auxiliary')\n" + body +
           "  deallocate(coeff,result,phase,alpha,active)\n"
           "  call stop_clock('compute_auxiliary')\n" + old[old.index(END):])
    for a, b in (
        ("complex(DP) :: fact, zsum, bb, alpha, u1, u2, u3, fact_alpha_bb",
         "complex(DP) :: fact, zsum, u1, u2, u3"),
        ("complex(DP), allocatable ::  sk (:), qgm(:), aux (:,:,:)",
         "complex(DP), allocatable :: qgm(:), aux (:,:,:)"),
        ("complex(DP), allocatable :: alpha_array(:)",
         ("complex(DP), allocatable :: coeff(:,:),result(:,:),phase(:),alpha(:,:)\n"
          "  integer :: j,first,last,np,lane,nlane,ncol\n  logical, allocatable :: active(:)")),
        ("  allocate (alpha_array(ngm))\n", ""),
        ("  allocate (sk (  ngm))\n", ""),
        ("  deallocate (sk)\n", ""),
        ("  deallocate (alpha_array)\n", ""),
    ):
        new = once(new, a, b)
    return new


def main(args, stream):
    """Read pinned source bytes from the caller's input stream, never a path."""
    if args not in ([], ["cached"]):
        raise ValueError("expected no arguments or cached mode")
    old = checked_source(stream.read())
    base = cached(old) if args else old
    path = "PHonon/PH/addusddens_pulay.f90"
    print("".join(difflib.unified_diff(base.splitlines(keepends=True),
          transform(old).splitlines(keepends=True), "a/"+path, "b/"+path)), end="")


if __name__ == "__main__":
    main(sys.argv[1:], sys.stdin.buffer)
