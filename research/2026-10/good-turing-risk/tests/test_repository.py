import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

class TestRepository(unittest.TestCase):
    def test_research_index_present(self):
        self.assertTrue((ROOT / 'README.md').exists())
        self.assertTrue((ROOT / 'docs' / 'STATUS.md').exists())

if __name__ == '__main__':
    unittest.main()
