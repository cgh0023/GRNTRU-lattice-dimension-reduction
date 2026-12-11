# Implementation of inversion in the group ring Z_q[D_{2n}]
# Representation: element = (a, b) where a and b are lists of length n representing
# polynomials in r modulo r^n - 1: a(r) + b(r) * s.
# Multiplication rule uses s r^k = r^{-k} s, so rev maps c_k -> c_{-k mod n}.
#
# This implementation solves the linear system (2n equations) over Z_q to find
# x,y such that (a + b s)(x + y s) = 1. It requires q to be prime (so Z_q is a field).
#
# Example at the end shows finding inverse for a random invertible element.
import random
import re
from typing import List, Optional, Tuple
import numpy as np
from time import time
def poly_sub(a: List[int], b: List[int], q: int) -> List[int]:
    n = len(a)
    return [(a[i] - b[i]) % q for i in range(n)]

def poly_add(u: List[int], v: List[int], q: int) -> List[int]:
    n = len(u)
    return [(u[i] + v[i]) % q for i in range(n)]

def poly_mul(u: List[int], v: List[int], q: int) -> List[int]:
    n = len(u)
    res = [0] * n
    for i in range(n):
        ui = u[i]
        if ui == 0:
            continue
        for j in range(n):
            idx = i + j
            coef = ui * v[j] % q
            if idx < n:
                # normal term
                res[idx] = (res[idx] + coef) % q
            else:
                # wrap-around term, but multiply by -1 because r^n = -1
                res[idx - n] = (res[idx - n] - coef) % q
    return res

def poly_rev(u: List[int]) -> List[int]:
    n = len(u)
    res = [0] * n
    for k in range(n):
        exp = (2*n - k)%(2*n)

        if exp < n:
            res[exp] = (res[exp] + u[k]) % q
        else:
            idx = exp - n
            res[idx] = (res[idx] - u[k]) % q
    return res

class DihedralGroupRing:
    def __init__(self, n: int, q: int):
        self.n = n
        self.q = q

    def is_unit(self, element: Tuple[List[int], List[int]]) -> bool:
        return self.invert(element) is not None
    
    def mul(self, a: Tuple[List[int], List[int]], b: Tuple[List[int], List[int]]) -> Tuple[List[int], List[int]]:
        """(a0 + a1*s)*(b0 + b1*s) = (a0*b0 + a1*rev(b1)) + (a0*b1 + a1*rev(b0))*s"""
        a0, a1 = a
        b0, b1 = b
        q, n = self.q, self.n
        part0 = poly_add(poly_mul(a0, b0, q), poly_mul(poly_rev(a1), b1, q), q)
        part1 = poly_add(poly_mul(poly_rev(a0), b1, q), poly_mul(a1, b0, q), q)
        return part0, part1

    def invert(self, element: Tuple[List[int], List[int]]) -> Optional[Tuple[List[int], List[int]]]:
        a, b = element
        q, n = self.q, self.n
        
        # 方法1: 使用矩阵表示求逆
        M = mapstoM(element)
        MM = Matrix(Integers(q), M)
        inv_M = MM.inverse()
        
        if inv_M is None:
            return None
        

        inv_a = [inv_M[0, i] for i in range(n)]
        inv_b = [inv_M[0, i + n] for i in range(n)]
        
        return inv_a, inv_b
    def random_element(self) -> Tuple[List[int], List[int]]:
        return ([random.randrange(self.q) for _ in range(self.n)],
                [random.randrange(self.q) for _ in range(self.n)])


def randomKey(n,d1,d2):
    N = n*2
    positions = list(range(N))
    random.shuffle(positions)

    pos_ones = positions[:d1]
    pos_neg_ones = positions[d1:d1+d2]

    coeffs = [0] * N
    for idx in pos_ones:
        coeffs[idx] = 1
    for idx in pos_neg_ones:
        coeffs[idx] = -1   # 转为模 q 下的等价类
    return (coeffs[:n],coeffs[n:])

def mapstoM(f):
    l = len(f[0])
    f0 = f[0]
    f1 = f[1]
    F0 = np.zeros((l,l),dtype=int)
    F1 = np.zeros((l,l),dtype=int)
    for i in range(n):
        F0[0][i] = f0[i]
    for i in range(1,n):
        for j in range(1,n):
            F0[i][j] = F0[i-1][j-1]
        F0[i][0] = -F0[i-1][n-1]
    
    for i in range(n):
        F1[0][i] = f1[i]
    for i in range(1,n):
        for j in range(0,n-1):
            F1[i][j] = F1[i-1][j+1]
        F1[i][n-1] = -F1[i-1][0]
    MF = np.block([[F0, F1],[F1, F0]])
    return MF
def seiv1(f_0,f_1):

    fsum = [a + b for a, b in zip(f_0, f_1)]
    # print(fsum)
    for num in fsum:
        if(num%2!=0):
            return False

    fmin = [a - b for a, b in zip(f_0, f_1)]
    # print(fmin)
    for num in fmin:
        if(num%2!=0):
            return False
    return True
n = 128
q = 65537
R = DihedralGroupRing(n, q)
# f = ([1, 1, 0, -1, 0, 0, -1, 1], [1, 0, 0, 1, -1, -1, 1, -1])

# g = ([1600, 1600, 1600, 1600, 0, 0, 1, 0], [1, 0, 1, 1, 1600, 0, 1, 0])

f = randomKey(n,2*n//3,2*n//3-1)
g = randomKey(n,2*n//3,2*n//3)

# f = randomKey(n,n//3,n//3)
# g = randomKey(n,n//3,n//3)
print(f)
# print(g)
# f=([-1, 0, 1, 1, 1, -1, 0, 1], [0, 0, -1, -1, 1, -1, 1, 0])
# g=([0, 0, -1, -1, 0, 0, 1, 1], [1, -1, 0, 0, 1, 1, -1, -1])
# f=([0, 0, -1, -1, 1, -1, 1, 0],[-1, 0, 1, 1, 1, -1, 0, 1])
# g=([1, -1, 0, 0, 1, 1, -1, -1], [0, 0, -1, -1, 0, 0, 1, 1])


# print(f)
# print(g)
f_inv = R.invert(f)
h = R.mul(f_inv, g)
# print(h)
print(h)
# print(R.mul(f,f_inv))
h0=h[0]
h1=h[1]
f0=f[0]
f1=f[1]

H0 = np.zeros((n,n),dtype=int)
H1 = np.zeros((n,n),dtype=int)
for i in range(n):
    H0[0][i] = h0[i]
for i in range(1,n):
    for j in range(1,n):
        H0[i][j] = H0[i-1][j-1]
    H0[i][0] = -H0[i-1][n-1]

for i in range(n):
    H1[0][i] = h1[i]
for i in range(1,n):
    for j in range(0,n-1):
        H1[i][j] = H1[i-1][j+1]
    H1[i][n-1] = -H1[i-1][0]

# F0 = np.zeros((n,n),dtype=int)
# F1 = np.zeros((n,n),dtype=int)
# for i in range(n):
#     F0[0][i] = f0[i]
# for i in range(1,n):
#     for j in range(1,n):
#         F0[i][j] = F0[i-1][j-1]
#     F0[i][0] = -F0[i-1][n-1]

# for i in range(n):
#     F1[0][i] = f1[i]
# for i in range(1,n):
#     for j in range(0,n-1):
#         F1[i][j] = F1[i-1][j+1]
#     F1[i][n-1] = -F1[i-1][0]
# print((F0+F1)[0])
# print((F0+F1)[4])
H = np.block([[H0, H1],[H1, H0]])

Mzero = np.zeros((2*n,2*n),dtype=int)
MI = np.zeros((2*n,2*n),dtype=int)
for i in range(2*n):
    MI[i][i]=1
MH = np.block([[MI, H],[Mzero, q*MI]])
# print(MH)

np.savetxt('B_0_without_backets.txt',MH,fmt='%d')
with open('B_0.txt','w') as f:
    np.set_printoptions(edgeitems=600)
    print(MH, file = f)
time1 = time()
# os.system('fplll -a bkz -b 15 B_0.txt -f longdouble > B_0_reduced.txt')
os.system('fplll -a bkz -b 20 -f mpfr -p 120 B_0.txt > B_0_reduced.txt')
# os.system('fplll -a lll B_0.txt > B_0_reduced.txt')
time2 = time()
print(time2-time1)
with open('B_0_reduced.txt', 'r', encoding='utf-8') as fi:
    line = fi.readline().strip()

cleaned_line = line.replace('[', '').replace(']', '')[0:]

str_list = cleaned_line.split()
int_list = [int(num) for num in str_list]

f = int_list[:2*n] 
# print(f)
f=(f[:n],f[n:])
g=R.mul(f,h)
cnt1 = 0
print(g)
for num in g[0]:
    if(num==1):
        cnt1 = cnt1+1
for num in g[1]:
    if(num==1):
        cnt1 = cnt1+1
if(cnt1 == 2*n//3):
    print(g,"suc")


# time2 = time()
# matrixs = []
# with open('B_0_reduced.txt', 'r') as f:
#     for line in f:
#         line = line.strip()
#         if not line:         
#             continue

#         numbers = re.findall(r'-?\d+', line)
#         if numbers:           
#             row = list(map(int, numbers))
#             matrixs.append(row)
# submatrix = [row[:n] for row in matrixs[:n]]
# time3=time()
# # print(submatrix)
# for guess_f_0 in submatrix:
#     for guess_f_1 in submatrix:
#         guess_f_1_ = guess_f_1[n//2:]+ [-x for x in guess_f_1[:n//2]]

#         if(seiv1(guess_f_0,guess_f_1_)):
#             fsum = [(a + b)//2 for a, b in zip(guess_f_0, guess_f_1_)]
#             fmin = [(a - b)//2 for a, b in zip(guess_f_0, guess_f_1_)]
#             f = (fsum, fmin)
#             g = R.mul(f,h)
#             cnt1 = 0

#             for num in g[0]:
#                 if(num==1):
#                     cnt1 += 1
#             for num in g[1]:
#                 if(num==1):
#                     cnt1 +=1
#             if(cnt1 == 2*n//3):
#                 time4 = time()
#                 print(time2-time1+time4-time3)
#                 exit()
# # Try random elements until we find an invertible one
# for attempt in range(1, 101):
#     # el = R.random_element()
#     el = randomKey(n,n//3,n//3-1)
#     inv = R.invert(el)
#     if inv is not None:
#         # Verify
#         prod = gr_mul(el, inv, q)
#         # should be (1, 0)
#         print("Found invertible element on attempt", attempt)
#         print("a =", el[0])
#         print("b =", el[1])
#         print("inverse x =", inv[0])
#         print("inverse y =", inv[1])
#         print("product = (a0, a1) =", prod)
#         break
# else:
#     print("No invertible element found in 100 tries. Try different q or more attempts.")


