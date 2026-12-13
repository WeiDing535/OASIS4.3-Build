from pathlib import Path
import tempfile
import unittest
from integrity import check_partition, run


class Checks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.audit = self.root / "audit"
        self.audit.mkdir()

    def test_snapshot(self):
        p = self.root / "文件 a"
        p.write_bytes(b"a")
        (self.root / "empty").touch()
        run("snapshot", self.audit)
        with self.assertRaises(FileExistsError):
            run("snapshot", self.audit)
        self.assertEqual(run("check", self.audit)[0], 0)
        p.write_bytes(b"b")
        (self.root / "empty").rename(self.root / "new")
        self.assertEqual(run("check", self.audit), (1, {
            "changed": [p.name], "missing": ["empty"], "added": ["new"]}))

    def test_links(self):
        link = self.root / "link"
        link.symlink_to(".")
        run("snapshot", self.audit)
        link.unlink()
        link.symlink_to("../missing")
        self.assertEqual(run("check", self.audit)[1]["changed"], ["link"])

    def test_duplicate_keys(self):
        (self.audit / "baseline.json").write_text('{"x":1,"x":2}')
        with self.assertRaises(ValueError):
            run("check", self.audit)

    def test_valid(self):
        self.assertEqual(check_partition([1,2,3], [1,2], [3], [2]), (3,2,1,1))

    def test_invalid(self):
        for work, test, used in [
            ([1,2], [3], [3]), ([1,2], [3], [4]), ([1,2], [2,3], []),
            ([1], [3], []), ([1,1,2], [3], []), ([1,2,3], [], [])]:
            with self.subTest(work=work, test=test, used=used):
                with self.assertRaises(ValueError):
                    check_partition([1,2,3], work, test, used)
