"""Add independent binary128 witnesses to the direct native fixture."""
import sys
from pathlib import Path

from upstream_native import generate, once


def augment(source):
    source = once(source, " deallocate(r1,r2,r4,r5)", " call quad_check(i)\n deallocate(r1,r2,r4,r5)")
    oracle = Path(__file__).with_name("quad_oracle.inc").read_text()
    return once(source, "end program", "contains\n"+oracle+"end program")


if __name__ == "__main__":
    print(augment(generate(*sys.argv[1:3])))
