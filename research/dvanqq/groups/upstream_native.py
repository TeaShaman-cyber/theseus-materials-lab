"""Compare the actual official GEMV loop directly with the grouped patch."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import native_harness as nh
from make_groups import EXTRA


def once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"fixture anchor mismatch: {old}")
    return text.replace(old, new)


def adapt_header():
    # Keep the newer official qvan2 ABI. Stub checks omega and otherwise
    # retains the donor's synthetic augmentation function.
    h = once(nh.HEADER, "qvan2(n,ih,jh,nt,qmod,q,ylm)",
             "qvan2(n,ih,jh,nt,qmod,cell_volume,q,ylm)")
    h = once(h, "qmod(n),ylm(n,1)", "qmod(n),ylm(n,1),cell_volume")
    return once(h, "q=cmplx(cos", "if(cell_volume/=omega) stop 8\nq=cmplx(cos")


def adapt_driver():
    d = once(nh.DRIVER, "do i=1,6", "do i=1,9")
    d = once(d, "n=80;ng=2049;projectors=1", "n=80;ng=2049;projectors=3")
    d = once(d, "n=80;ng=49204;projectors=1;gamma=.true.",
             "n=80;ng=8193;projectors=4;gamma=.false.")
    d = once(d, " end select", """ case(7)
 ng=0;gamma=.true.
 case(8)
 ng=129
 case(9)
 n=1;ng=257;projectors=4
 end select""")
    return once(d, " call setup(n,ng,subset,gamma,projectors)",
                """ call setup(n,ng,subset,gamma,projectors)
 if(i==8) then
  nat_l=0
  deallocate(atomo_l)
  allocate(atomo_l(0))
 endif""")


def generate(original, candidate):
    old = nh.extract(original, "original", False)
    new = nh.extract(candidate, "candidate", True)
    new = once(new, "complex(dp) :: skval\n",
               "complex(dp) :: skval\n" + EXTRA.replace("GROUP_SIZE", "4"))
    return adapt_header() + old + new + adapt_driver()


if __name__ == "__main__":
    print(generate(*sys.argv[1:3]))
