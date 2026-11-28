"""References longer than MAX_REFERENCE_BP are refused before they are downloaded."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cycle.preprocess.reference_genome import ReferenceGenomeResolver


class TestReferenceSizeGate(unittest.TestCase):
    def resolver(self, tmp):
        with patch("shutil.which", return_value="/fake"):
            return ReferenceGenomeResolver(output_dir=tmp)

    def test_host_genome_is_refused_without_download(self):
        with tempfile.TemporaryDirectory() as tmp:
            r = self.resolver(tmp)
            with patch.object(r, "_query_taxon", return_value="GCF_000001405.40"), \
                 patch.object(ReferenceGenomeResolver, "_length", return_value=3_099_441_038), \
                 patch.object(r, "_download") as download:
                self.assertIsNone(r.resolve_one("human blood metagenome"))
        download.assert_not_called()
        self.assertEqual(r.refused["human blood metagenome"], ("GCF_000001405.40", 3_099_441_038))

    def test_bacterial_genome_is_downloaded(self):
        with tempfile.TemporaryDirectory() as tmp:
            fai = Path(tmp) / "g.fna.fai"
            fai.write_text("chr\t5000000\t0\t80\t81\n")
            r = self.resolver(tmp)
            info = {"accession": "GCF_1", "fasta": Path(tmp) / "g.fna", "fai": fai}
            with patch.object(r, "_query_taxon", return_value="GCF_1"), \
                 patch.object(ReferenceGenomeResolver, "_length", return_value=5_000_000), \
                 patch.object(r, "_download", return_value=info):
                self.assertEqual(r.resolve_one("Escherichia coli"), info)
        self.assertEqual(r.refused, {})


if __name__ == "__main__":
    unittest.main()
