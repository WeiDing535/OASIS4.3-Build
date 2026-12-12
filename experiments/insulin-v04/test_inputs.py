import os
import stat
import unittest
from pathlib import Path

EXPECTED_FILES = frozenset({"native.mtz", "sad.mtz", "map_phases.mtz"})


class TestInputFolder(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = os.environ.get("INPUT_FOLDER")
        if not folder:
            raise unittest.SkipTest("Set INPUT_FOLDER to the folder to validate")
        cls.folder = Path(folder)

    def test_folder_is_a_real_directory(self):
        self.assertTrue(self.folder.exists(), f"{self.folder} does not exist")
        self.assertFalse(self.folder.is_symlink(), f"{self.folder} is a symlink")
        self.assertTrue(self.folder.is_dir(), f"{self.folder} is not a directory")

    def test_contains_exactly_three_regular_files(self):
        entries = list(self.folder.iterdir())
        names = {entry.name for entry in entries}

        self.assertEqual(
            names,
            EXPECTED_FILES,
            f"Expected exactly {sorted(EXPECTED_FILES)}, found {sorted(names)}",
        )
        self.assertEqual(len(entries), 3)

        for entry in entries:
            self.assertFalse(entry.is_symlink(), f"{entry} is a symlink")
            self.assertTrue(
                stat.S_ISREG(entry.lstat().st_mode),
                f"{entry} is not a regular file",
            )

    def test_contains_no_symlinks(self):
        for root, dirs, files in os.walk(self.folder, followlinks=False):
            for name in dirs + files:
                path = Path(root) / name
                self.assertFalse(path.is_symlink(), f"Symlink found: {path}")
