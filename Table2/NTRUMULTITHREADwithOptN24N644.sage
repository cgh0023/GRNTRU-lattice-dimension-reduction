import random
import numpy as np
import os
from time import time
import multiprocessing as mp
from itertools import product

# -------------------------- 基础函数 -------------------------------------

def minusone_num(n,n2,poly):
    list_ = sage_poly_to_coeff_vector(n,n2,poly)
    cnt = 0
    for num in list_:
        if(num == q-1):
            cnt+=1
    return cnt


def one_num(n, n2, poly):
    list_ = sage_poly_to_coeff_vector(n, n2, poly)
    cnt = 0
    for num in list_:
        if num == 1:
            cnt += 1
    return cnt

def right_cyclic_shift(vec, k):
    vec = np.array(vec)
    n = len(vec)
    if n == 0:
        return vec
    full_cycles = k // n
    m = k % n
    shifted_vec = np.concatenate([vec[-m:], vec[:-m]]) if m != 0 else vec.copy()
    if full_cycles % 2 == 1:
        shifted_vec = -shifted_vec
    if m > 0:
        shifted_vec[:m] = -shifted_vec[:m]
    return shifted_vec

def split_shift_sum(n, n2, v, k):
    v = np.array(v)
    assert len(v) == n * n2
    n_parts = n2
    part_len = len(v) // n_parts
    parts = [v[i*part_len:(i+1)*part_len] for i in range(n_parts)]
    shifted_parts = [right_cyclic_shift(part, i*k) for i, part in enumerate(parts)]
    result = sum(shifted_parts) % q
    return result

def coeff_list_to_x_poly(coeff_list, x, Fq, n):
    poly = sum(Fq(coeff) * x^i for i, coeff in enumerate(coeff_list))
    poly = poly % (x^n + 1)
    return poly

def sage_poly_to_coeff_vector(n, n2, f):
    f_poly = f.lift()
    x, y = f_poly.parent().gens()
    coeff_vec = [0] * (n2 * n)
    for monom, coeff in f_poly.dict().items():
        i, j = monom
        index = j * n + i
        coeff_vec[index] = int(coeff)
    return coeff_vec

# -------------------------- 矩阵乘法（商环中）-----------------------------
def poly_matrix_mult(mat1, mat2, R):
    m = len(mat1)
    p = len(mat2)
    k = len(mat2[0]) if p > 0 else 0
    result = [[R(0) for _ in range(k)] for _ in range(m)]
    for i in range(m):
        for j in range(k):
            total = R(0)
            for t in range(p):
                total += mat1[i][t] * mat2[t][j]
            result[i][j] = total
    return result

# -------------------------- 全局参数 -------------------------------------
q = 65537
Fq = GF(q)
n = 64         # 可根据需要修改
n2 = 4
k = n // n2
R.<x, y> = PolynomialRing(Fq)
I = R.ideal([x^n + 1, y^n2 + 1])
R = R.quotient(I)

# -------------------------- 生成 f, g, h ----------------------------------
positions = list(range(n2*n))
random.shuffle(positions)
positions_ = list(range(n2*n))
random.shuffle(positions_)

pos_ones = positions[:n2*n//3]
pos_neg_ones = positions[n*n2//3 : n*n2//3*2-1]
pos_ones_ = positions_[:n*n2//3]
pos_neg_ones_ = positions_[n*n2//3 : n*n2//3*2]

f_vector = [0] * (n2*n)
for idx in pos_ones:
    f_vector[idx] = 1
for idx in pos_neg_ones:
    f_vector[idx] = -1 % q

g_vector = [0] * (n2*n)
for idx in pos_ones_:
    g_vector[idx] = 1
for idx in pos_neg_ones_:
    g_vector[idx] = -1 % q

f_exp = 0
g_exp = 0
for j in range(n2):
    for i in range(n):
        f_exp += f_vector[n*j+i] * x^i * y^j
        g_exp += g_vector[n*j+i] * x^i * y^j
f = R(f_exp)
g = R(g_exp)
f_inv = f^(-1)
h = f_inv * g
print("目标g中1的个数:", one_num(n, n2, g))

# -------------------------- 格基约简得到 f_list ----------------------------
h_vector = sage_poly_to_coeff_vector(n, n2, h)
timea = 0
f_list = []   # 每个元素是一元多项式模 x^n+1（属于 Fq[x]/(x^n+1)）
for t in range(1, n2+1):
    t_ = 2*t - 1
    h_0 = split_shift_sum(n, n2, h_vector, n//n2 * t_)
    w = 1
    H = np.zeros((n, n), dtype=int)
    for i in range(n):
        H[0][i] = h_0[i]
    for i in range(1, n):
        for j in range(1, n):
            H[i][j] = H[i-1][j-1]
        H[i][0] = -H[i-1][n-1]

    B = np.zeros((2*n, 2*n), dtype=int)
    for i in range(n):
        B[i][i] = w
        for j in range(n):
            B[i][n+j] = H[i][j]
    for i in range(n, 2*n):
        B[i][i] = q

    with open('B_0.txt', 'w') as fi:
        np.set_printoptions(edgeitems=600)
        print(B, file=fi)
    time1 = time()
    os.system('fplll -a bkz -b 15 B_0.txt > B_0_reduced.txt')
    time2 = time()
    timea += time2 - time1

    with open('B_0_reduced.txt', 'r') as fi:
        line = fi.readline().strip()
    cleaned_line = line.replace('[', '').replace(']', '')[0:]
    str_list = cleaned_line.split()
    int_list = [int(num) for num in str_list]
    half_len = len(int_list) // 2
    f_ = int_list[:half_len]
    f_poly = coeff_list_to_x_poly(f_, x, Fq, n)
    f_list.append(f_poly)

# -------------------------- 预计算偏移多项式 --------------------------------
pre_shifted = [[None]*n for _ in range(n2)]
for i in range(n2):
    for b in range(n):
        pre_shifted[i][b] = R(f_list[i] * (x^b))

invmat = [[49153,16384*x^(3*k),16384*x^(2*k),16384*x^(k)],
          [49153,16384*x^k,49153*x^(2*k),16384*x^(3*k)],
          [49153,49153*x^(3*k),16384*x^(2*k),49153*x^(k)],
          [49153,49153*x^k,49153*x^(2*k),49153*x^(3*k)]]
invmat_poly = [[R(elem) for elem in row] for row in invmat]

# -------------------------- 并行穷举（带早期过滤）----------------------------
TARGET_ONES = n2 * n // 3

def is_valid_f1(poly):
    """
    检查 poly (R 中元素，且只含 x) 的系数是否只包含 0,1,-1（即 0,1,q-1）。
    """
    lifted = poly.lift()
    for monom, coeff in lifted.dict().items():
        i, j = monom
        if j != 0:          # 忽略含 y 的项（理论上不会出现）
            continue
        if coeff not in (0, 1, q-1):
            return False
    return True

def is_valid(poly):

    lifted = poly.lift()
    # print(lifted.dict().items())
    for monom, coeff in lifted.dict().items():
        i, j = monom
        if coeff not in (0, 1, q-1):
            return False
    return True

# def worker(a1, a2, a3, a4, b1, b2):
#     f0 = a1 * pre_shifted[0][b1]
#     f1 = a2 * pre_shifted[1][b2]
#     for b3 in range(n):
#         f2 = a3 * pre_shifted[2][b3]
#         for b4 in range(n):
#             f3 = a4 * pre_shifted[3][b4]
#             guess_f = [[f0, f1, f2, f3]]
#             mul_res = poly_matrix_mult(guess_f, invmat_poly, R)[0]   # 一行四列
#             f1_poly = mul_res[0]
#             if not is_valid_f1(f1_poly):
#                 continue
#             f2_poly, f3_poly, f4_poly = mul_res[1:]
#             f_candidate = f1_poly + f2_poly*y + f3_poly*y^2 + f4_poly*y^3

#             if(not is_valid(f_candidate)):
#                 continue
#             # if(one_num(n,n2,f_candidate)!=85 or minusone_num(n,n2,f_candidate)!=84):
#             #     continue
#             g_candidate = f_candidate * h

#             if(one_num(n,n2,f_candidate)==85 and minusone_num(n,n2,f_candidate)==84 one_num(n,n2,g_candidate)==85 and minusone_num(n,n2,g_candidate)==85):
#                 print("xxx",one_num(n,n2,f_candidate), minusone_num(n,n2,f_candidate),one_num(n,n2,g_candidate), minusone_num(n,n2,g_candidate))
#                 return (a1, a2, a3, a4, b1, b2, b3, b4, g_candidate)
#             #若f中1和-1数量吻合, 但g中1和-1数量不吻合吻合，这时是得到了x^i*f,x^i*g. x^i*f,x^i*g是等长密钥，旋转即可得到f,g
#             for i in range(n):
#                 for j in range(n2):
#                     f_candidate = (x^i)*f_candidate*(y^j)
#                     # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
#                     if(one_num(n,n2,f_candidate)!=85 or minusone_num(n,n2,f_candidate)!=84):
#                         continue
#                     g_candidate=f_candidate*h
#                     if(one_num(n,n2,g_candidate)!=85 or minusone_num(n,n2,g_candidate)!=85):
#                         continue
#                     else:
#                         print("xx",one_num(n,n2,f_candidate), minusone_num(n,n2,f_candidate),one_num(n,n2,g_candidate), minusone_num(n,n2,g_candidate))
#                         return (a1, a2, a3, a4, b1, b2, b3, b4, g_candidate)

#     return None


def worker(a1, a2, a3, a4, b1, b2):
    f0 = a1 * pre_shifted[0][b1]
    f1 = a2 * pre_shifted[1][b2]
    for b3 in range(n):
        f2 = a3 * pre_shifted[2][b3]
        for b4 in range(n):
            f3 = a4 * pre_shifted[3][b4]
            guess_f = [[f0, f1, f2, f3]]
            mul_res = poly_matrix_mult(guess_f, invmat_poly, R)[0]   # 一行四列
            f1_poly = mul_res[0]
            if not is_valid_f1(f1_poly):
                continue
            f2_poly, f3_poly, f4_poly = mul_res[1:]
            f_candidate = f1_poly + f2_poly*y + f3_poly*y^2 + f4_poly*y^3

            if(not is_valid(f_candidate)):
                continue
            if(one_num(n,n2,f_candidate)!=85 or minusone_num(n,n2,f_candidate)!=84):
                continue
            g_candidate = f_candidate * h

            if(one_num(n,n2,g_candidate)==85 and minusone_num(n,n2,g_candidate)==85):
                print("xxx",one_num(n,n2,f_candidate), minusone_num(n,n2,f_candidate),one_num(n,n2,g_candidate), minusone_num(n,n2,g_candidate))
                return (a1, a2, a3, a4, b1, b2, b3, b4, g_candidate)
            #若f中1和-1数量吻合, 但g中1和-1数量不吻合吻合，这时是得到了x^i*f,x^i*g. x^i*f,x^i*g是等长密钥，旋转即可得到f,g
            for i in range(n):
                for j in range(n2):
                    f_candidate = (x^i)*f_candidate*(y^j)
                    # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
                    if(one_num(n,n2,f_candidate)!=85 or minusone_num(n,n2,f_candidate)!=84):
                        continue
                    g_candidate=f_candidate*h
                    if(one_num(n,n2,g_candidate)!=85 or minusone_num(n,n2,g_candidate)!=85):
                        continue
                    else:
                        print("xx",one_num(n,n2,f_candidate), minusone_num(n,n2,f_candidate),one_num(n,n2,g_candidate), minusone_num(n,n2,g_candidate))
                        return (a1, a2, a3, a4, b1, b2, b3, b4, g_candidate)

    return None


def run_parallel():
    mp.set_start_method('fork', force=True)
    pool = mp.Pool(processes=mp.cpu_count())
    tasks = []
    a_vals = [-1, 1]
    for a1, a2, a3, a4 in product(a_vals, repeat=4):
        for b1 in range(n):
            for b2 in range(n):
                tasks.append((a1, a2, a3, a4, b1, b2))
    async_results = [pool.apply_async(worker, task) for task in tasks]
    pool.close()
    for ar in async_results:
        res = ar.get(timeout=999999)
        if res is not None:
            pool.terminate()
            return res
    pool.join()
    return None

if __name__ == "__main__":
    time3 = time()
    found = run_parallel()
    time4 = time()
    if found:
        a1, a2, a3, a4, b1, b2, b3, b4, g_candidate = found
        print("找到正确的 g :", g_candidate)
        print("参数: a={},{},{},{}  b={},{},{},{}".format(a1,a2,a3,a4,b1,b2,b3,b4))
        print("格基约简 + 穷举总时间: {:.2f} 秒".format(timea + (time4 - time3)))
    else:
        print("未找到符合条件的 g")