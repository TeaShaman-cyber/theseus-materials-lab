"""Check the exact kernel transfer and reject changed source identities."""
import sys
import unittest
from pathlib import Path

from make_factor_patch import checked_source, transform


class PatchTests(unittest.TestCase):
    source = None
    def test_hash_gate(self):
        with self.assertRaises(ValueError):
            checked_source(b"unexpected upstream")

    def test_exact_pinned_source(self):
        if self.source is None:
            self.skipTest('requires pinned QE source; exercised in full regression')
        old = checked_source(self.source.read_bytes())
        new = transform(old)
        self.assertIn("call zgemm('N','N',ngm,ncol,np", new)
        self.assertIn("if(ngm>0.and.ncol>0)", new)
        self.assertIn("if(okpaw) becsumort(ig,na,is,mode)=zsum", new)
        self.assertIn("  !     convert aux to real space", new)
        self.assertEqual(new.count("call start_clock('compute_auxiliary')"), 1)
        self.assertEqual(new.count("call stop_clock('compute_auxiliary')"), 1)
        self.assertNotIn("stop 8", new)
        self.assertNotIn("alpha_array", new)


if __name__ == "__main__":
    PatchTests.source = Path(sys.argv.pop())
    unittest.main()
