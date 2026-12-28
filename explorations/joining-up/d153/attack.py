"""D153. Try broadband two-species exchange on a continuum of ray frequencies."""
import numpy as np
from scipy.linalg import expm

X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
I = np.eye(2)
phi = np.arccos(-.25)
pulse = [(np.pi / 2, X)]
corrected = pulse + [(np.pi, X * np.cos(phi) + sign * Z * np.sin(phi))
                     for sign in (1, -1)]


def survival(s, sequence):
    matrix = I
    for angle, axis in sequence:
        matrix = (np.cos(angle*s)*I - 1j*np.sin(angle*s)*axis) @ matrix
    product = I
    for angle, axis in sequence:
        product = expm(-1j*s*angle*axis) @ product
    np.testing.assert_allclose(matrix, product, atol=2e-14)
    return abs(matrix[0, 0])**2


if __name__ == "__main__":
    for width in (.25, .1, .05):
        for sequence in (pulse, corrected):
            z, w = np.polynomial.legendre.leggauss(64)
            loss = sum(weight * survival(1+width*x, sequence)
                       for x, weight in zip(z, w)) / 2
            if sequence is pulse:
                np.testing.assert_allclose(loss, (1-np.sinc(width))/2)
            print(f"{width:.2f}  {len(sequence)}  {loss:.10g}")
