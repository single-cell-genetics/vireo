import unittest

import numpy as np

from vireoSNP.utils.vcf_utils import parse_donor_GPb


class ParseDonorGPbTests(unittest.TestCase):
    def test_gt_calls(self):
        GT_prob = parse_donor_GPb([["0/0", "0|1", "1/0", "1/1"]], "GT")
        np.testing.assert_array_equal(GT_prob[0], np.eye(3)[[0, 1, 1, 2]])

    def test_gt_partially_missing_calls_are_uniform(self):
        codes = ["./.", ".|.", ".", "0/.", "./1", ".|0", "1|."]
        GT_prob = parse_donor_GPb([codes], "GT")
        np.testing.assert_allclose(GT_prob[0], np.full((len(codes), 3), 1 / 3))


if __name__ == "__main__":
    unittest.main()
