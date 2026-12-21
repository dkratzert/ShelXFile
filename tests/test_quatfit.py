import io
from contextlib import redirect_stdout
from unittest import TestCase

from shelxfile.fit.quatfit import matrix_minus_vect, matrix_plus_vect, transpose, centroid, mytest


class Test(TestCase):
    def test_matrix_minus_vect(self):
        source = [[-0.01453, 1.6659, 0.10966], [-0.00146, 0.26814, 0.06351], [-0.27813, -0.21605, 1.52795]]
        cent = [-0.09804, 0.57266333, 0.56704]

        self.assertEqual([[0.08351, 1.09323667, -0.45738], [0.09658, -0.30452333000000004, -0.50353],
                          [-0.18008999999999997, -0.78871333, 0.9609099999999999]], matrix_minus_vect(source, cent))
        self.assertEqual([[0, 0, 0], [1, 1, 1], [2, 2, 2]],
                         matrix_minus_vect([[1, 1, 1], [2, 2, 2], [3, 3, 3]], [1, 1, 1]))

    def test_matrix_plus_vect(self):
        source = [[-0.01453, 1.6659, 0.10966], [-0.00146, 0.26814, 0.06351], [-0.27813, -0.21605, 1.52795]]
        cent = [-0.09804, 0.57266333, 0.56704]
        self.assertEqual([[-0.11257, 2.23856333, 0.6767], [-0.0995, 0.84080333, 0.6305499999999999],
                          [-0.37617, 0.35661333000000006, 2.09499]], matrix_plus_vect(source, cent))
        self.assertEqual([[2, 2, 2], [3, 3, 3], [4, 4, 4]],
                         matrix_plus_vect([[1, 1, 1], [2, 2, 2], [3, 3, 3]], [1, 1, 1]))

    def test_transpose(self):
        m = [[1, 2, 3], [1, 2, 3], [1, 2, 3]]
        self.assertEqual([(1, 1, 1), (2, 2, 2), (3, 3, 3)], transpose(m))

    def test_centroid(self):
        self.assertEqual((-0.09804, 0.5726633333333333, 0.56704), centroid(
            [[-1.45300e-02, 1.66590e+00, 1.09660e-01], [-1.46000e-03, 2.68140e-01, 6.35100e-02],
             [-2.78130e-01, -2.16050e-01, 1.52795e+00]]))

    def test_fit_fragment_demo_output(self):
        expected = """
        Kabsch RMSD:    0.339
        C0d   1      0.13342089      0.24130563      0.55100894   11.0  0.04
        C1d   1      0.17619888      0.17902262      0.56452914   11.0  0.04
        C2d   1      0.08365746      0.12997794      0.52724057   11.0  0.04
        C3d   1     -0.02665530      0.12466866      0.55597929   11.0  0.04
        C4d   1      0.13521359      0.07155518      0.52290434   11.0  0.04
        C5d   1      0.05529952      0.15222482      0.46565980   11.0  0.04
        C6d   1      0.31578577      0.17095916      0.54271372   11.0  0.04
        C7d   1      0.38815031      0.22093469      0.56283111   11.0  0.04
        C8d   1      0.31213535      0.16969488      0.47643097   11.0  0.04
        C9d   1      0.37186868      0.11694406      0.56569282   11.0  0.04
        C10d   1      0.17345616      0.17029947      0.64030933   11.0  0.04
        C11d   1      0.27028472      0.20219330      0.67212698   11.0  0.04
        C12d   1      0.18465947      0.10785452      0.65628617   11.0  0.04
        C13d   1      0.06399788      0.19258933      0.66104906   11.0  0.04
        """
        out = io.StringIO()
        with redirect_stdout(out):
            mytest()
        self.assertEqual(expected.split(), out.getvalue().split())
