import random
import numpy as np
import os
from time import time


def is_valid_f1(poly):
    """
    检查 poly (R 中元素，且只含 x) 的系数是否只包含 0,1,-1（即 0,1,q-1）。
    """
    lifted = poly.lift()
    # print(lifted.dict().items())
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



def one_num(n,n2,poly):
    list_ = sage_poly_to_coeff_vector(n,n2,poly)
    cnt = 0
    for num in list_:
        if(num==1):
            cnt+=1
    return cnt

def minusone_num(n,n2,poly):
    list_ = sage_poly_to_coeff_vector(n,n2,poly)
    cnt = 0
    for num in list_:
        if(num == q-1):
            cnt+=1
    return cnt

def minone_num(n,n2,poly):
    list_ = sage_poly_to_coeff_vector(n,n2,poly)
    cnt = 0
    for num in list_:
        if(num==-1):
            cnt+=1
    return cnt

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

def coeff_list_to_x_poly(coeff_list, x, Fq, n):

    poly = sum(Fq(coeff) * x^i for i, coeff in enumerate(coeff_list))
    poly = poly % (x^n + 1)
    return poly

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
n2 = 2

# df1 = 42
# dfm1 = 41
# dg = 42

R.<x, y> = PolynomialRing(Fq)
I = R.ideal([x^n + 1, y^n2 + 1])
R = R.quotient(I)

positions = list(range(n2*n))
random.shuffle(positions)

positions_ = list(range(n2*n))
random.shuffle(positions_)

pos_ones = positions[:n2*n//3]
pos_neg_ones = positions[n*n2//3:n*n2//3*2-1]

pos_ones_ = positions_[:n*n2//3]
pos_neg_ones_ = positions_[n*n2//3:n*n2//3*2]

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
f_inv = f.inverse()
h = f_inv*g
print(one_num(n,n2,g))
print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g),minusone_num(n,n2,g))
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
# # h_vector = [937, 335, 769, 640, 642, 354, 472, 290, 123, 228, 345, 905, 914, 459, 615, 42, 696, 615, 686, 53, 8, 952, 744, 58, 141, 782, 163, 7, 116, 278, 761, 655, 208, 189, 103, 87, 709, 3, 710, 41, 986, 218, 745, 894, 581, 264, 415, 740, 299]

# print(split_shift_sum(h_vector, 0))
# print(split_shift_sum(g_vector, 0))
timea = 0
f_list = []
for t in range(1,n2+1):
    t_ = 2*t - 1
    h_0 = split_shift_sum(n,n2,h_vector, n//n2*t_)
    w = 1
    H = np.zeros((n, n), dtype=int)
    for i in range(n):
        H[0][i] = h_0[i]
    for i in range(1,n):
        for j in range(1,n):
            H[i][j] = H[i-1][j-1]
        H[i][0] = -H[i-1][n-1]

    B = np.zeros((2*n, 2*n), dtype=int)
    for i in range(n):
        B[i][i]=w
        for j in range(n):
            B[i][n+j] = H[i][j]
    for i in range(n,2*n):
        B[i][i]=q

    np.savetxt('B_0_without_backets.txt',B,fmt='%d')

    with __builtins__.open('B_0.txt', 'w') as fi:
        np.set_printoptions(edgeitems=600)
        print(B, file = fi)
    time1 = time()
    os.system('fplll -a bkz -b 15 B_0.txt -f longdouble > B_0_reduced.txt')
    # print(split_shift_sum(n,n2,f_vector, n//n2))
    time2 = time()
    timea += time2-time1
    with open('B_0_reduced.txt', 'r', encoding='utf-8') as fi:
        line = fi.readline().strip()

    cleaned_line = line.replace('[', '').replace(']', '')[0:]

    str_list = cleaned_line.split()
    int_list = [int(num) for num in str_list]
    half_len = len(int_list) // 2 
    f_ = int_list[:half_len] 
    f_poly = coeff_list_to_x_poly(f_, x, Fq, n)
    f_list.append(f_poly)

# print(sage_poly_to_coeff_vector(n,n2,f))
# print(sage_poly_to_coeff_vector(n,n2,h))
# print(sage_poly_to_coeff_vector(n,n2,g))

# for b1 in range(n):
#     print(f_list[0]*(x^b1)%(x^n+1))
time3 = time()
enum = [-1,1]
for a1 in enum:
    for a2 in enum:
        for b1 in range(n):
            for b2 in range(n):
                guess_f = [[a1*f_list[0]*(x^b1)%(x^n+1), a2*f_list[1]*(x^b2)%(x^n+1)]]
                # mat1 = [[1,1],[x^4,-x^4]]
                invmat = [[32769,-32769*x^32],[32769,32769*x^32]]

                f1 = R(poly_matrix_mult(guess_f, invmat, Fq, n)[0][0])


                f2 = R(poly_matrix_mult(guess_f, invmat, Fq, n)[0][1])
                if not is_valid_f1(f1):
                    continue
                if not is_valid(f):
                    continue
                f = f1 + f2*y
                g_=f*h
                # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
                if(one_num(n,n2,f)==42 and minusone_num(n,n2,f)==41 and one_num(n,n2,g_)==42 and minusone_num(n,n2,g_)==42):
                    time4 = time()
                    print(timea + time4-time3)
                    print(one_num(n,n2,g_))
                    print(one_num(n,n2,f))
                    exit()


                for i in range(2*n):
                    for j in range(2):
                        f = (x^i)*f*(y^j)
                        # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
                        if(one_num(n,n2,f)!=42 or minusone_num(n,n2,f)!=41):
                            continue
                        g_=f*h
                        if(one_num(n,n2,g_)!=42 or minusone_num(n,n2,g_)!=42):
                            continue
                        else:
                            time4 = time()
                            print(timea + time4-time3)
                            print(one_num(n,n2,g_))
                            print(one_num(n,n2,f))
                            exit()


# for a1 in enum:
#     for a2 in enum:
#         for b1 in range(n):
#             for b2 in range(n):
#                 guess_f = [[a1*f_list[0]*(x^b1)%(x^n+1), a2*f_list[1]*(x^b2)%(x^n+1)]]
#                 # mat1 = [[1,1],[x^4,-x^4]]
#                 invmat = [[32769,-32769*x^32],[32769,32769*x^32]]

#                 f1 = R(poly_matrix_mult(guess_f, invmat, Fq, n)[0][0])


#                 f2 = R(poly_matrix_mult(guess_f, invmat, Fq, n)[0][1])
#                 if not is_valid_f1(f1):
#                     continue
#                 if not is_valid(f):
#                     continue
#                 f = f1 + f2*y
#                 if(one_num(n,n2,f)!=42 or minusone_num(n,n2,f)!=41):
#                     continue
#                 g_=f*h

#                 # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
#                 if(one_num(n,n2,g_)==42 and minusone_num(n,n2,g_)==41):
#                     time4 = time()
#                     print(timea + time4-time3)
#                     print(one_num(n,n2,g_))
#                     print(one_num(n,n2,f))
#                     exit()

#                 #若f中1和-1数量吻合, 但g中1和-1数量不吻合吻合，这时是得到了x^i*f,x^i*g. x^i*f,x^i*g是等长密钥，旋转即可得到f,g
#                 for i in range(2*n):
#                     for j in range(2):
#                         f = (x^i)*f*(y^j)
#                         # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
#                         if(one_num(n,n2,f)!=42 or minusone_num(n,n2,f)!=41):
#                             continue
#                         g_=f*h
#                         if(one_num(n,n2,g_)!=42 or minusone_num(n,n2,g_)!=42):
#                             continue
#                         else:
#                             time4 = time()
#                             print(timea + time4-time3)
#                             print(one_num(n,n2,g_))
#                             print(one_num(n,n2,f))
#                             exit()

                
                # print(one_num(n,n2,f),minusone_num(n,n2,f),one_num(n,n2,g_),minusone_num(n,n2,g_))
                # # if(one_num(n,n2,f)!=42 or minusone_num(n,n2,f)!=42):
                # #     f = 
                # # if not is_valid(f):
                # #     continue
                # # g_=f*h

                # # print(f)
                # # print(g_)

                # # exit()
                # # print(g_)
                # # print(one_num(n,n2,g_))
                # # print(one_num(n,n2,g_))
                # if(one_num(n, n2, g_)==42):
                #     time4 = time()
                # print(g_)
                # print(timea + time4-time3)
                # print(one_num(n,n2,g_))
                # print(one_num(n,n2,f))
                # exit()
                #     exit()
                # if(f*h==g):

                #     print(f)
                #     time4 = time()
                #     print(timea+time4-time3)
                #     exit()

        # break
        # if(f*h==g):
        #     print(f)
        #     break