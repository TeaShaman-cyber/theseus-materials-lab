"""Replace only the band-combination ZAXPY loop by ZGEMM."""
import difflib
import hashlib
import sys
from pathlib import Path

OLD = """  dpsi (:,:) = (0.d0, 0.d0)
  wgt = 2.d0 * weight / omega
  do ibnd = 1, nbnd_occ (ikk)
     do jbnd = 1, nbnd
        call zaxpy (npwq, ps1(ibnd,jbnd), evq(1,jbnd), 1, dpsi(1,ibnd), 1)
     enddo
"""
NEW = """  dpsi (:,:) = (0.d0, 0.d0)
  wgt = 2.d0 * weight / omega
  ! dpsi(G,i) = sum_j evq(G,j)*ps1(i,j); transpose, not adjoint.
  if (npwq > 0 .and. nbnd_occ(ikk) > 0 .and. nbnd > 0) then
     call zgemm('N','T',npwq,nbnd_occ(ikk),nbnd,(1.d0,0.d0), &
                evq,size(evq,1),ps1,size(ps1,1),(0.d0,0.d0),dpsi,size(dpsi,1))
  endif
  do ibnd = 1, nbnd_occ (ikk)
"""


def transform(old):
    if old.count(OLD) != 1:
        raise ValueError("unexpected incdrhous source")
    return old.replace(OLD, NEW, 1)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    old = path.read_text()
    expected = Path(__file__).with_name("source.sha256").read_text().strip()
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit("source hash mismatch")
    new = transform(old)
    print("".join(difflib.unified_diff(old.splitlines(keepends=True),new.splitlines(keepends=True),
                "a/PHonon/PH/incdrhous.f90","b/PHonon/PH/incdrhous.f90")),end="")
