import io
import random
import unittest

from metax.cross_model.ParallelJointAnalysis import gene_blocks
from metax.misc import DataFrameStreamer

HEADER = ["GENE", "RSID1", "RSID2", "VALUE"]


def _rows(genes, sizes, sep="\t"):
    return [sep.join([g, "rs%d" % i, "rs%d" % (i + 1), "0.5"]) for g, n in zip(genes, sizes) for i in range(n)]


def _frames(lines, skip=None):
    return [d.values.tolist() for d in DataFrameStreamer.stream_lines(lines, HEADER, "GENE", additional_skip_row_check=skip)]


class TestGeneBlocks(unittest.TestCase):
    def check(self, rows, block_size, final_newline=True):
        text = "\n".join(rows) + ("\n" if final_newline else "")
        blocks = [b.decode() for b in gene_blocks(io.BytesIO(text.encode()), block_size)]
        self.assertEqual("".join(blocks), text)
        genes = [{l.split()[0] for l in b.splitlines()} for b in blocks]
        for i, a in enumerate(genes):
            for b in genes[i + 1:]:
                self.assertFalse(a & b, "gene split across blocks")
        skip = lambda x: x[1].endswith("3")
        self.assertEqual([f for b in blocks for f in _frames(b.splitlines(), skip)], _frames(rows, skip))
        return blocks

    def test_random_layouts(self):
        rng = random.Random(1)
        for _ in range(300):
            n = rng.randint(1, 12)
            # G1 is a prefix of G10, G11...
            rows = _rows(["G%d" % i for i in range(n)], [rng.randint(1, 30) for _ in range(n)], rng.choice("\t "))
            self.check(rows, rng.choice([1, 7, 64, 300, 5000]), rng.random() < 0.5)

    def test_makes_several_blocks(self):
        self.assertGreater(len(self.check(_rows(["A", "B", "C", "D"], [20] * 4), 300)), 1)

    def test_empty(self):
        self.assertEqual(list(gene_blocks(io.BytesIO(b""))), [])


if __name__ == "__main__":
    unittest.main()
