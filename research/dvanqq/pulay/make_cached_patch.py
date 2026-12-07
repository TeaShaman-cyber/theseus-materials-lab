"""Generate minimal atom-major Pulay patch from tested kernel."""
import difflib
import hashlib
import sys
from pathlib import Path

from native_compare import BEGIN, END, SHA


def transform(old):
    body = Path(__file__).with_name("cached.inc").read_text()
    body = body[body.index("do na=1,nat"):body.rindex("end subroutine")]
    # Preserve the upstream auxiliary clock call; timings of the extracted
    # fixture use a stub, not the actual QE clock.
    body = body.replace("          fact_alpha_bb=fact*becsum(ijh,na,is)",
                        "        endif\n        call start_clock('compute_auxiliary')\n"
                        "        if(active(ipert)) then\n          fact_alpha_bb=fact*becsum(ijh,na,is)")
    new = old[:old.index(BEGIN)] + "  ! Reuse atom phase and displacement across projector pairs.\n" + body + "  !\n" + old[old.index(END):]
    for a,b in (
        ("complex(DP), allocatable :: alpha_array(:)", "complex(DP), allocatable :: acache(:,:), phase(:)\n  logical, allocatable :: active(:)"),
        ("allocate (alpha_array(ngm))", "allocate (acache(ngm,npe),phase(ngm),active(npe))"),
        ("deallocate (alpha_array)", "deallocate (acache,phase,active)"),
    ):
        if new.count(a)!=1:
            raise ValueError(f"source anchor changed: {a}")
        new=new.replace(a,b)
    return new


if __name__=="__main__":
    raw=Path(sys.argv[1]).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA:
        raise ValueError("unexpected upstream source")
    old=raw.decode()
    new=transform(old)
    print("".join(difflib.unified_diff(old.splitlines(keepends=True),new.splitlines(keepends=True),
          "a/PHonon/PH/addusddens_pulay.f90","b/PHonon/PH/addusddens_pulay.f90")),end="")
