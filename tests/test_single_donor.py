import csv
import gzip
import tempfile
import unittest

import numpy as np
from scipy.sparse import csc_matrix

from vireoSNP import vireo_wrap
from vireoSNP.utils.io_utils import write_donor_id


class SingleDonorTests(unittest.TestCase):
    def test_single_donor_from_larger_fixed_panel(self):
        n_vars = 12
        depth = csc_matrix(np.full((n_vars, 2), 16))
        alt = csc_matrix((n_vars, 2), dtype=int)
        panel = np.tile([[0.998, 0.001, 0.001], [0.001, 0.001, 0.998]], (n_vars, 1, 1))
        result = vireo_wrap(alt, depth, GT_prior=panel, n_donor=1, learn_GT=False,
                            n_init=1, nproc=1, random_seed=42)

        np.testing.assert_allclose(result["ID_prob"], np.ones((2, 1)))
        self.assertEqual(result["doublet_prob"].shape, (2, 0))
        np.testing.assert_allclose(result["doublet_LLR"], np.zeros(2))

        with tempfile.TemporaryDirectory() as directory:
            write_donor_id(directory, ["donorA"], ["cell1", "cell2"],
                           np.full(2, n_vars), result)
            with open(directory + "/donor_ids.tsv", newline="") as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            self.assertEqual([row["donor_id"] for row in rows], ["donorA", "donorA"])
            self.assertEqual([row["best_doublet"] for row in rows], ["NA", "NA"])
            self.assertEqual([float(row["prob_doublet"]) for row in rows], [0.0, 0.0])
            with gzip.open(directory + "/prob_doublet.tsv.gz", "rt") as stream:
                self.assertEqual(stream.read().splitlines(), ["cell", "cell1", "cell2"])
