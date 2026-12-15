"""5B §1. One time reflection, two speeds, a single outer support bound."""
import numpy as np
from scipy.special import gamma, jv

MASS = np.diag([1., 4.])
GRADIENT = np.array([[2., 1.], [1., 2.]])
RADIUS = 0.3


def time_gram(momentum):
    # K_ab(t+s) = sum_j U_aj U_bj exp[-E_j(t+s)]/(2 E_j).
    energy2, vectors = np.linalg.eigh(MASS + momentum**2 * GRADIENT)
    energy = np.sqrt(energy2)
    times = np.array([0.07, 0.23, 0.59, 1.10, 1.77])
    decay = np.exp(-np.add.outer(times, times)[:, :, None] * energy) / (2 * energy)
    blocks = np.einsum("ijm,am,bm->iajb", decay, vectors, vectors)
    return blocks.reshape(2 * len(times), -1)


def pulse(distances, cutoff):
    # Initial velocity on field 1: (1-r²/R²)_+^12. Invert its 3D radial
    # Fourier transform at t=1 using a midpoint rule and both eigenmodes.
    step = 0.125
    k = np.arange(step / 2, cutoff, step)
    x = k * RADIUS
    transform = np.pi**1.5 * RADIUS**3 * gamma(13) * (2 / x)**13.5 * jv(13.5, x)
    energies2, vectors = np.linalg.eigh(MASS + k[:, None, None]**2 * GRADIENT)
    modes = np.sinc(np.sqrt(energies2) / np.pi) * vectors[:, 0, :]
    propagated = np.einsum("kam,km->ka", vectors, modes)
    radial = np.sinc(np.outer(distances, k) / np.pi)
    weights = step * k**2 * transform / (2 * np.pi**2)
    return np.einsum("rk,k,ka->ra", radial, weights, propagated)


def main():
    speeds = np.sqrt(np.linalg.eigvalsh(GRADIENT))
    print("특성속도", speeds, "  t=1 외곽 반지름", RADIUS + speeds[-1])
    minimum = min(np.linalg.eigvalsh(time_gram(k))[0] for k in np.linspace(0, 8, 33))
    print(f"시간축 RP, 33개 운동량의 최소 고유값 {minimum:.3e} (허용 오차 1e-12)")
    distances = np.array([1.0, 1.7, 2.1, 2.2, 2.5])
    response = pulse(distances, 768)
    error = np.max(abs(response - pulse(distances, 384)))
    print("거리       첫 장          둘째 장")
    for distance, (first, second) in zip(distances, response):
        print(f"{distance:4.1f}   {first: .6e}   {second: .6e}")
    outside = distances > RADIUS + speeds[-1]
    if (minimum < -1e-12 or not np.allclose(speeds, [1, np.sqrt(3)])
            or not error < 1e-11 or np.max(abs(response[outside])) > 1e-11
            or np.min(abs(response[1])) < 1e-4):
        raise ArithmeticError("시간 반사 또는 전파 검사가 예상 범위를 벗어났습니다.")
    print(f"PASS  절단 변화 {error:.2e}. 느린 파면 밖에도 신호가 있고 외곽 너머에서는 사라집니다.")


if __name__ == "__main__":
    main()
