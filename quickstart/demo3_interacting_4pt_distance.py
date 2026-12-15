"""N3 §6 and N4 §4. Recompute the KL diagonal and the 1/3 minor.

Standalone data subset: N4 results/distance/competition.csv (normal=0,
law=1, both=1, kappa=0.02). Columns: L, full, Q13, Wick, 4+2, sixth.
The higher-point integrals are archived inputs, not fitted asymptotics.
"""
import numpy as np
from scipy.special import i1, k1, roots_legendre

ROWS = [
    (1.0, 0, -3.562148181691667e-11, 1.1445110591869679e-11, 1.534356732271052e-13, -7.245534318664235e-16),
    (1.0, 1, 5.154800151666606e-10, 1.1445110591869679e-11, 3.556269881336685e-13, -2.6882629512899847e-15),
    (2.0, 0, -7.251616718218866e-16, 8.536651000261088e-16, 6.1124917179423354e-18, -1.2022118296458513e-20),
    (2.0, 1, 2.400646420097267e-12, 8.536651000261088e-16, 1.0359178562315539e-17, -2.9232372724459014e-20),
    (3.0, 0, -1.617659779539055e-19, 3.092257690661178e-19, 1.6624258746495883e-21, -2.4533141336081114e-24),
    (3.0, 1, 1.8273940405950843e-14, 3.092257690661178e-19, 2.6293996381834393e-21, -5.648537045837523e-24),
    (4.0, 0, -8.153612248763088e-23, 2.0111190580628632e-22, 9.246934717714875e-25, -1.1882082470507749e-27),
    (4.0, 1, 1.7402692458268918e-16, 2.0111190580628632e-22, 1.4387450194170872e-24, -2.7304608397389122e-27),
    (5.0, 0, -6.177025847329209e-26, 1.7801252500700247e-25, 7.431179274806345e-28, -8.8085999533276e-31),
    (5.0, 1, 1.8759990588204435e-18, 1.7801252500700247e-25, 1.1498578311858208e-27, -2.0295073563843827e-30),
]


def linear_norm(distance, order):
    # X = (-Delta + 1) f. The pole at lambda=1 drops out of Q11.
    x, weights = roots_legendre(order)
    lam = 4.5 + 0.5 * x
    mass = np.sqrt(lam)
    radius = 0.35 * (1 + x)
    bump = np.exp(1 - 1 / (1 - (radius / 0.7)**2))
    integrand = i1(np.outer(mass, radius)) * (0.35 * weights * radius**2 * bump)
    form = (4 * np.pi**2 / mass) * integrand.sum(axis=1)
    green = mass * k1(mass * distance) / (4 * np.pi**2 * distance)
    return 0.4 * 0.5 * np.dot(weights, (1 - lam)**2 * form**2 * green)


def main():
    # N3 results/vertex/exact_null_rows.csv, normal=0, kappa=+0.02.
    q11, q13, q33 = 0., -5.174135917672034e-5, 1.2844506584014503
    det = q11*q33 - abs(q13)**2
    if not det < 0:
        raise ArithmeticError("N3 null-row check failed")
    print(f"N3  Q11=0, Q13={q13:.5e}, det={det:.5e}. 유한한 Q33으로는 양성을 회복할 수 없습니다.")
    print("N4  L      Q11        R(극점 외선)   R(전체 KL 외선)    전체 KL 판정")
    ratios = {}
    for length, full, cross, wick, fourth, sixth in ROWS:
        norm = linear_norm(2 * length, 96)
        if abs(linear_norm(2 * length, 64) / norm - 1) > 1e-8:
            raise ArithmeticError("KL quadrature has not converged")
        cubic = wick + fourth + sixth
        if not (norm > 0 and cubic > 0):
            raise ArithmeticError("Expected positive diagonal entries")
        ratios[length, full] = abs(cross)**2 / (norm * cubic)
    for length in range(1, 6):
        pole, full = ratios[length, 0], ratios[length, 1]
        label = "RP 위반" if full > 1 else "이 검사에서 미검출"
        print(f"   {length:2d}   {linear_norm(2*length, 96):.4e}   {pole:.5e}     {full:.5e}    {label}")
    if not (ratios[3, 1] < 1 < ratios[4, 1] and abs(ratios[5, 1] - 50.4701) < 0.001
            and ratios[5, 0] < 1e-12):
        raise ArithmeticError("Unexpected distance dependence")
    print("PASS  R > 1이면 det = Q11 Q33 (1 − R) < 0입니다.")


if __name__ == "__main__":
    main()
