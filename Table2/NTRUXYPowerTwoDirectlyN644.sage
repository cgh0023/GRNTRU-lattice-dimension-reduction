import random
import numpy as np
import os
from time import time

def count_coeff_ones(n,n2,poly):
    list_ = sage_poly_to_coeff_vector(n,n2,poly)
    cnt = 0
    for num in list_:
        if(num==1):
            cnt+=1
    return cnt
def right_cyclic_shift(vec, k):
    vec = np.array(vec)  # 确保数值类型兼容取反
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
    assert len(v) == n*n2
    n_parts = n2
    part_len = len(v) // n_parts
    parts = [v[i*part_len:(i+1)*part_len] for i in range(n_parts)]

    shifted_parts = []
    i=0
    for part in parts:
        shifted_parts.append(right_cyclic_shift(part, i*k))
        i+=1
    result = sum(shifted_parts)%q
    return result

def coeff_list_to_x_poly(f_vector,n,n2):
    f_exp = 0
    for j in range(n2):
        for i in range(n):
            f_exp += f_vector[n*j+i]*x^i*y^j
    
    return R(f_exp)

def poly_matrix_mult(mat1, mat2, Fq, n):

    m = len(mat1)
    p = len(mat2)
    k = len(mat2[0]) if p > 0 else 0

    result = [[Fq(0)*x^0 for _ in range(k)] for _ in range(m)]
    
    for i in range(m):     
        for j in range(k):  
            sum_poly = 0
            for t in range(p):   
                sum_poly += (mat1[i][t] * mat2[t][j]) % (x^n + 1)
        
            result[i][j] = sum_poly % (x^n + 1)
    
    return result

def sage_poly_to_coeff_vector(n,n2,f):
    f_poly = f.lift()  

    x, y = f_poly.parent().gens()

    coeff_vec = [0]*(n2*n)

    for monom, coeff in f_poly.dict().items(): 
        i, j = monom
        index = j*n + i
        coeff_vec[index] = int(coeff) 

    return coeff_vec



q = 65537
Fq = GF(q)
n = 64
n2 = 4
R.<x, y> = PolynomialRing(Fq)
I = R.ideal([x^n + 1, y^n2 + 1])
R = R.quotient(I)
def main():
    positions = list(range(n2*n))
    random.shuffle(positions)

    positions_ = list(range(n2*n))
    random.shuffle(positions_)

    pos_ones = positions[:2*n//3]
    pos_neg_ones = positions[n//3:n//3*2-1]

    pos_ones_ = positions_[:2*n//3]
    pos_neg_ones_ = positions_[n//3:n//3*2]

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

    # f_vector = [0, 0, 0, 1, 0, 0, 0, 0, 430, 1, 0, 0, 0, 0, 0, 0]
    # g_vector = [1, 0, 0, 0, 0, 430, 0, 0, 0, 0, 0, 0, 430, 0, 0, 1]
    f_exp = 0
    g_exp = 0
    for j in range(n2):
        for i in range(n):
            f_exp += f_vector[n*j+i]*x^i*y^j
    f = R(f_exp)
    for j in range(n2):
        for i in range(n):
            g_exp += g_vector[n*j+i]*x^i*y^j
    g = R(g_exp)
    # print(sage_poly_to_coeff_vector(f))
    # print(g)
    f_inv = f^(-1)

    h = f_inv*g
    # print(h)

    # print(sage_poly_to_coeff_vector(n,n2,h))
    # print(f*h)
    # print(sage_poly_to_coeff_vector(n,n2,f))
    # print(sage_poly_to_coeff_vector(n,n2,g))


    # L1 = [222, 101, 319, 367, 393, 41, 44, 34]
    # L2 = [197, 411, 420, 15, 78, 103, 103, 264]
    # L3 = [-78, -103, -103, -264, 197, 411, 420, 15]
    # L = [0]*8
    # for i in range(8):
    #     L[i] = (L1[i]-L3[i])%q
    # print(L)
    # print(sage_poly_to_coeff_vector(f*h))
    # print(sage_poly_to_coeff_vector(h))
    h_vector = sage_poly_to_coeff_vector(n,n2,h)
    # print(f)
    # # h_vector = [937, 335, 769, 640, 642, 354, 472, 290, 123, 228, 345, 905, 914, 459, 615, 21, 696, 615, 686, 53, 8, 952, 744, 58, 141, 782, 163, 7, 116, 278, 761, 655, 208, 189, 103, 87, 709, 3, 710, 20, 986, 218, 745, 894, 581, 264, 415, 740, 299]

    # print(split_shift_sum(h_vector, 0))
    # print(split_shift_sum(g_vector, 0))

    h_0 = h_vector[:n]
    h_1 = h_vector[n:2*n]
    h_2 = h_vector[2*n:3*n]
    h_3 = h_vector[3*n:4*n]
    w = 1

    # H = np.zeros((n*n2, n*n2), dtype=int)

    H0 = np.zeros((n, n), dtype=int)
    for i in range(n):
        H0[0][i] = h_0[i]
    for i in range(1,n):
        for j in range(1,n):
            H0[i][j] = H0[i-1][j-1]
        H0[i][0] = -H0[i-1][n-1]

    H1 = np.zeros((n, n), dtype=int)
    for i in range(n):
        H1[0][i] = h_1[i]
    for i in range(1,n):
        for j in range(1,n):
            H1[i][j] = H1[i-1][j-1]
        H1[i][0] = -H1[i-1][n-1]
        
    H2 = np.zeros((n, n), dtype=int)
    for i in range(n):
        H2[0][i] = h_2[i]
    for i in range(1,n):
        for j in range(1,n):
            H2[i][j] = H2[i-1][j-1]
        H2[i][0] = -H2[i-1][n-1]

    H3 = np.zeros((n, n), dtype=int)
    for i in range(n):
        H3[0][i] = h_3[i]
    for i in range(1,n):
        for j in range(1,n):
            H3[i][j] = H3[i-1][j-1]
        H3[i][0] = -H3[i-1][n-1]

    H = np.block([
        [H0,  H1, H2,H3],
        [-H3, H0,H1, H2],
        [-H2,-H3, H0,H1],
        [-H1,-H2,-H3, H0]
    ])

    B = np.zeros((2*n*n2, 2*n*n2), dtype=int)
    for i in range(n*n2):
        B[i][i]=w
        for j in range(n*n2):
            B[i][n*n2+j] = H[i][j]
    for i in range(n*n2,2*n*n2):
        B[i][i]=q

    np.savetxt('B_0_without_backets.txt',B,fmt='%d')

    with __builtins__.open('B_0.txt', 'w') as fi:
        np.set_printoptions(edgeitems=600)
        print(B, file = fi)
    start_time = time()
    os.system('fplll -a bkz -b 15 -f mpfr -p 140 B_0.txt > B_0_reduced.txt')
    end_time2 = time()
    print(end_time2-start_time)
    with open('B_0_reduced.txt', 'r', encoding='utf-8') as fi:
        line = fi.readline().strip()

    cleaned_line = line.replace('[', '').replace(']', '')[0:]

    str_list = cleaned_line.split()
    int_list = [int(num) for num in str_list]
    half_len = len(int_list) // 2 
    f_ = int_list[:half_len] 
    f_poly = coeff_list_to_x_poly(f_,n,n2)
    print(f_poly)
    # f__inv = f_poly.inverse()
    g_ = f_poly*h
    print(g_)

    end_time = time()
    print(end_time-start_time)
    return(end_time-start_time)


            # break
            # if(f*h==g):
            #     print(f)
            #     break

dir=[]
for i in range(1):
    dir.append(main())
print(0)
#print(sum(dir)/10)