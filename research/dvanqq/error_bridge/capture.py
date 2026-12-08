"""Bounded read-only sampling at the prepared Pulay update; diagnostic builds only."""

import sys
from pathlib import Path

UPDATE = "        aux(:,is,ipert)=aux(:,is,ipert)+phase*(result(:,lane)+alpha(:,ipert)*result(:,nlane+is))"


def once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"capture anchor mismatch: {old}")
    return text.replace(old, new, 1)


def instrument(text):
    text = once(
        text,
        "  USE kinds, only : DP",
        """  USE kinds, only : DP
  USE iso_fortran_env, ONLY : int64
  USE io_global, ONLY : ionode, stdout""",
    )
    text = once(
        text,
        "  integer :: j,first,last,np,lane,nlane,ncol",
        """  integer :: j,first,last,np,lane,nlane,ncol
  integer, save :: sample_count=0
  integer :: sample_idx, sample_g(3)
  logical :: sample_capture
  complex(DP) :: sample_a(3)""",
    )
    before = """        sample_capture = ionode .and. ngm>=3 .and. sample_count<48
        if(sample_capture) then
          sample_g=[1, max(2,ngm/2), ngm]
          sample_a=aux(sample_g,is,ipert)
        endif
"""
    after = """
        if(sample_capture) then
          do sample_idx=1,3
            ig=sample_g(sample_idx)
            write(stdout,'(A,5(1X,I0),12(1X,Z16.16))') 'QE_PULAY_SAMPLE', &
              mode0,na,is,ipert,ig, &
"""
    expressions = (
        "sample_a(sample_idx)",
        "alpha(ig,ipert)",
        "result(ig,nlane+is)",
        "result(ig,lane)",
        "phase(ig)",
        "aux(ig,is,ipert)",
    )
    after += ", &\n".join(
        f"              transfer(real({x},DP),0_int64), transfer(aimag({x}),0_int64)"
        for x in expressions
    )
    after += """
            sample_count=sample_count+1
          enddo
        endif"""
    return once(text, UPDATE, before + UPDATE + after)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    path.write_text(instrument(path.read_text()))
