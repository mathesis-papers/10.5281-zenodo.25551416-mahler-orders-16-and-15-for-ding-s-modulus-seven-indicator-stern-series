"""Exact finite certificates for the modulus-seven indicator series (Python >= 3.8)."""
from itertools import combinations
from math import prod

MOD = 103
c = [0, 1] * 8


def digits():
    even = [[0]*16 for _ in c]
    odd = [[0]*16 for _ in c]
    even[0][0] = even[15][15] = 1
    odd[3][0] = odd[4][0] = 1
    odd[15][15] = 2
    for r in range(7):
        j = 1 + 2*r
        i = 1 + 2*((r+1) % 7)
        even[i][j] = even[i+1][j] = even[i+1][j+1] = 1
        k = 15 if r == 6 else 1 + 2*(r*pow(1+r, -1, 7) % 7)
        odd[k][j] = odd[k][j+1] = 1
        if k != 15:
            odd[k+1][j+1] = 1
    return even, odd


E, O = digits()


def pencil(z):
    return [[(a + z*b) % MOD for a,b in zip(e,o)] for e,o in zip(E,O)]


def multiply(row, matrix):
    return [sum(a*b for a,b in zip(row,col)) % MOD for col in zip(*matrix)]


def det(a):
    a = [row[:] for row in a]
    out = 1
    for i in range(len(a)):
        pivot = next((j for j in range(i, len(a)) if a[j][i] % MOD), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            out = -out
        v = a[i][i] % MOD
        out = out * v % MOD
        inv = pow(v, -1, MOD)
        for j in range(i + 1, len(a)):
            q = a[j][i] * inv % MOD
            for k in range(i, len(a)):
                a[j][k] = (a[j][k] - q * a[i][k]) % MOD
    return out % MOD


def check():
    # Direct evaluation of (10.1), independent of the digit matrices.
    a = [0, 1]
    for m in range(2, 4097):
        n = m // 2
        a.append(a[n] if m % 2 == 0 else a[n] + a[n + int(a[n]%7 != 0)])
    V = [[1]+[0]*15]
    for n in range(1,4096):
        u,v = a[n:n+2]
        w = [0]*16
        if u%7:
            j = 1 + 2*(v*pow(u,-1,7)%7)
            w[j:j+2] = [u,v]
        else:
            w[15] = u
        V.append(w)
    for n,w in enumerate(V):
        mat = (E,O)[n%2]
        if w != [sum(b*t for b,t in zip(row,V[n//2])) for row in mat] or sum(w[1::2]) != a[n]:
            raise ArithmeticError(n)
    indices = list(range(21)) + [22,23,24,26,27,32,36,37,39,44,48]
    B = [V[n] + (V[n-1] if n else [0]*16) for n in indices]
    # At each step append the undilated output row for the new last index.
    R, z = [c], 2
    for _ in range(16):
        R = [multiply(row, pencil(z)) for row in R] + [c]
        z = z*z % MOD
    T = R + [V[0]]
    values = [det(rows) for rows in combinations(T, 16)]
    certificate = (det(B), len(values), prod(values) % MOD, values[0])
    if certificate != (93, 153, 41, 15) or 0 in values:
        raise ArithmeticError(certificate)
    print("Digit vectors and outputs agree for 0 <= n < 4096.")
    print("Modulo 103, det B = 93.")
    print("All 153 maximal minors of T(2) are nonzero modulo 103. Their product is 41.")

    # Two equations, one with the constant in place of the last dilation.
    for rows in [R, R[:16] + [V[0]]]:
        minors = [(-1)**i * det(rows[:i] + rows[i+1:]) % MOD for i in range(17)]
        if any(multiply(minors, rows)) or not all(minors) or minors[-1] != 15:
            raise ArithmeticError(minors)
        print("Signed minors:", minors)


if __name__ == "__main__":
    check()
