"""Degree-13 comparison of Section 11.4 (Table 20).

Compares the axis-symmetric 34-node formula of Cools and Haegemans
(Numerical Integration III, 1988, Table 5; Report TW 97, K.U.Leuven, 1987)
with the certified fully symmetric 37-node formula of this work.
All sums are evaluated in 80-digit arithmetic with mpmath.
Usage: python3 computations/compare_degree13.py > results/compare_degree13_output.txt
"""
import mpmath as mp

mp.mp.dps = 80
M = mp.mpf

# Cools-Haegemans, degree 13, 34 nodes: (weight, x, y); orbit {(+-x, +-y)}
CH34 = [
    ("0.14675653680798431952e-01", "0.97084145628783128898", "0.95593179096689091471"),
    ("0.48743666991953118455e-01", "0.97807330793341075191", "0.42894915102532286556"),
    ("0.56900468029363611081e-01", "0.63485996686866684139", "0.95881070580943323414"),
    ("0.95096768685478529734e-01", "0.85851645966349155403", "0.76669953234797546208"),
    ("0.18288210009670276165", "0.32911947592344472557", "0.77164012758840595297"),
    ("0.21196385810455460617", "0.63634830596022636753", "0.42919860037968932078"),
    ("0.15494213253739927167", "0.86096474861481041724", "0"),
    ("0.28421134159438089346", "0.34361304855128819407", "0"),
    ("-0.57380073193847828881e-04", "0", "1.3397692774119525237"),
    ("0.65196725575202960798e-01", "0", "0.97100647517299086576"),
    ("0.27518214918850860383", "0", "0.41869424565861141351"),
]

# This work, degree 13, 37 nodes: (node weight, a, b); orbit under the dihedral group
OURS37 = [
    ("0.29856881607730838768", "0", "0"),
    ("0.21183480187246974432", "0.69645988570391778516", "0"),
    ("0.010065014920470616473", "0.93742307805723498267", "0.93742307805723498267"),
    ("0.25501050423631673810", "0.37647912006287324046", "0.37647912006287324046"),
    ("0.032015014277110828212", "0.96875245055491799431", "0.79671740728711697262"),
    ("0.070018997538075047623", "0.95019743043615988956", "0.27086873547778183817"),
    ("0.12218972566052202626", "0.80369238892249036815", "0.56727238197953975405"),
]


def expand(gens, swap):
    nodes = []
    for w, x, y in gens:
        w, x, y = M(w), M(x), M(y)
        pts = set()
        for sx in (1, -1):
            for sy in (1, -1):
                pts.add((sx * x, sy * y))
                if swap:
                    pts.add((sy * y, sx * x))
        nodes += [(w, px, py) for px, py in pts]
    return nodes


def moment(a, b):
    return M(0) if a % 2 or b % 2 else M(4) / ((a + 1) * (b + 1))


def inside(nodes):
    return all(abs(x) <= 1 and abs(y) <= 1 for _, x, y in nodes)


E = mp.e - 1 / mp.e
TESTS = {
    "g1": (lambda x, y: mp.exp(x + y), E**2, False),
    "g2": (lambda x, y: 1 / (M("1.1") - x), 2 * mp.log(21), False),
    "g3": (lambda x, y: mp.sqrt((1 - x * x) * (1 - y * y)), mp.pi**2 / 4, True),
    "g4": (lambda x, y: (x * x + y * y) ** M(1.5),
           M(8) / 5 * mp.quad(lambda t: mp.sec(t) ** 5, [0, mp.pi / 4]), False),
    "exp(2x+y)": (lambda x, y: mp.exp(2 * x + y), mp.sinh(2) * E, False),
    "exp(x+2y)": (lambda x, y: mp.exp(x + 2 * y), mp.sinh(2) * E, False),
}

for name, nodes in (("Cools-Haegemans", expand(CH34, False)), ("this work", expand(OURS37, True))):
    print(f"{name}: N = {len(nodes)}")
    print("  min w      =", mp.nstr(min(w for w, _, _ in nodes), 3))
    print("  sum |w|    =", mp.nstr(sum(abs(w) for w, _, _ in nodes), 6))
    print("  max |x_i|  =", mp.nstr(max(max(abs(x), abs(y)) for _, x, y in nodes), 4))
    err13 = max(abs(sum(w * x**a * y**(d - a) for w, x, y in nodes) - moment(a, d - a))
                for d in range(14) for a in range(d + 1))
    print("  max monomial error, degree <= 13:", mp.nstr(err13, 3))
    for a, b in ((14, 0), (0, 14)):
        print(f"  error on x^{a} y^{b}:", mp.nstr(sum(w * x**a * y**b for w, x, y in nodes) - moment(a, b), 3))
    for t, (f, exact, needs_square) in TESTS.items():
        if needs_square and not inside(nodes):
            print(f"  {t}: undefined (node outside the square)")
            continue
        print(f"  {t}:", mp.nstr(abs(sum(w * f(x, y) for w, x, y in nodes) - exact), 3))
