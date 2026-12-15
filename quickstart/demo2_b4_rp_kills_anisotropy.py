"""Euclidean 6A. A real RP witness from paired tangential momenta."""
import numpy as np

TIMES = np.array([0.07, 0.23, 0.59, 1.10, 1.77])


def reflected_kernel(degrees, fast_speed_squared=3.):
    # Rotate the normal from e0 towards e1. After diagonalizing G0,
    # the slow component has propagator b/(ab - 1.5²).
    theta = np.deg2rad(degrees)
    tangent = 0.8
    transverse2 = 0.5**2 + 0.3**2
    q = np.poly1d([1., 0.])
    a = q**2 + tangent**2 + transverse2 + 2.5
    spatial2 = (q * np.sin(theta) + tangent * np.cos(theta))**2 + transverse2
    b = a + (fast_speed_squared - 1) * spatial2
    denominator = a*b - 1.5**2
    poles = denominator.r[denominator.r.imag < 0]
    if len(poles) != 2:
        raise ArithmeticError("Expected two poles below the real axis")
    # Positive time sum: close exp(-iqu) in the lower half plane.
    weights = -1j * b(poles) / denominator.deriv()(poles)
    sums = np.add.outer(TIMES, TIMES)
    return np.exp(-1j * sums[:, :, None] * poles) @ weights


def main():
    print("각도   |반에르미트 부분|     ±운동량 쌍의 최소 고유값     등속 대조")
    for angle in (0, 5, 15, 30, 45, 60, 75, 85, 90):
        kernel = reflected_kernel(angle)
        defect = np.linalg.norm(kernel - kernel.conj().T) / 2
        # Pair k with -k before diagonalization. The unpaired matrix is complex symmetric.
        minimum = np.linalg.eigvalsh(kernel.real)[0]
        control = np.linalg.eigvalsh(reflected_kernel(angle, 1.).real)[0]
        print(f"{angle:3d}°     {defect:12.4e}           {minimum: .8e}     {control: .2e}")
        if control < -1e-12 or (angle in (0, 90) and (minimum < -1e-12 or defect > 1e-12)):
            raise ArithmeticError("Axis or equal-speed control failed")
        if 0 < angle < 90 and not (minimum < -1e-8 and defect > 1e-6):
            raise ArithmeticError("Tilted-plane test failed")
        if angle == 45 and not (defect > 1e-6 and abs(minimum + 3.72456545e-5) < 1e-12):
            raise ArithmeticError("Missing B4 witness")
    print("PASS  45° 법선은 B₄ 반사에 해당합니다. 이 방향 하나에서 음수가 나오면 다중 방향 RP에 실패합니다.")


if __name__ == "__main__":
    main()
