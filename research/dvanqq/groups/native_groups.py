"""Use the existing native fixture to compare v1 and grouped v2."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import native_harness as nh
from make_groups import EXTRA


def main():
    first, second = sys.argv[1:3]
    reference = nh.extract(first, "original", True)
    candidate = nh.extract(second, "candidate", True)
    candidate = candidate.replace("complex(dp) :: skval\n",
                                  "complex(dp) :: skval\n" + EXTRA.replace("GROUP_SIZE", "4"), 1)
    driver = nh.DRIVER.replace("n=80;ng=2049;projectors=1", "n=80;ng=2049;projectors=3")
    driver = driver.replace("n=80;ng=49204;projectors=1;gamma=.true.",
                            "n=80;ng=8193;projectors=4;gamma=.false.")
    print(nh.HEADER + reference + candidate + driver)


if __name__ == "__main__":
    main()
