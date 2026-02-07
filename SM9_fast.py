import hashlib
from secrets import randbits

digest_size = 32
default_pcmode = 1

q = 0xB640000002A3A6F1D603AB4FF58EC74521F2934B1A7AEEDBE56F9B27E351457D
u5 = 0x16C80000005474DE3AC07569FEB1D8E8A43E5269634F5DDB7CADF364FC6A28AF
N = 0xB640000002A3A6F1D603AB4FF58EC74449F2934B18EA8BEEE56EE19CD69ECF25
x_p1 = 0x93DE051D62BF718FF5ED0704487D01D6E1E4086909DC3280E8C4E4817C66DDDD
y_p1 = 0x21FE8DDA4F21E607631065125C395BBC1C1C00CBFA6024350C464CD70A3EA616
x_p2 = [0x85AEF3D078640C98597B6027B441A01FF1DD2C190F5E93C454806C11D8806141,
        0x3722755292130B08D2AAB97FD34EC120EE265948D19C17ABF9B7213BAF82D65B]
y_p2 = [0x17509B092E845C1266BA0D262CBEE6ED0736A96FA347C8BD856DC76B84EBEB96,
        0xA7CF28D519BE3DA65F3170153D278FF247EFBA98A71A08116215BBA5C999A7C7]

P1 = (x_p1, y_p1, 1)
P2 = (x_p2[::-1], y_p2[::-1], [1, 0])
_b1, _b2 = 5, [0, 5]
alpha1 = 0x3F23EA58E5720BDB843C6CFA9C08674947C5C86E0DDD04EDA91D8354377B698B
alpha2 = 0xF300000002A3A6F2780272354F8B78F4D5FC11967BE65334
alpha3 = 0x6C648DE5DC0A3F2CF55ACC93EE0BAF159F9D411806DC5177F5B21FD3DA24D011
alpha4 = 0xF300000002A3A6F2780272354F8B78F4D5FC11967BE65333
alpha5 = 0x2D40A38CF6983351711E5F99520347CC57D778A9F8FF4C8A4C949C7FA2A96686
_2_inv = 0x5B2000000151D378EB01D5A7FAC763A290F949A58D3D776DF2B7CD93F1A8A2BF
_3div2 = 0x5B2000000151D378EB01D5A7FAC763A290F949A58D3D776DF2B7CD93F1A8A2C0
R_ate_a_NAF = '00100000000000000000000000000000000000010001020200020200101000020'
t_NAF = '10000000000000000000000000000000000000102020010000201020001010'
hlen = 40

def mod_inv(a, mod=q):
    if a == 0:
        return 0
    lm, low, hm, high = 1, a % mod, 0, mod
    while low > 1:
        r = high // low
        lm, low, hm, high = hm - lm * r, high - low * r, lm, low
    return lm % mod

def fq_sqrt(a):
    z = pow(a, 2 * u5 + 1, q)
    if z == 1:
        return pow(a, u5 + 1, q)
    if z == q - 1:
        return (2 * a * pow(4 * a, u5, q)) % q
    return None

def fq2_add(a, b):
    (a0, a1), (b0, b1) = a, b
    return [(a0 + b0) % q, (a1 + b1) % q]

def fq2_sub(a, b):
    (a0, a1), (b0, b1) = a, b
    return [(a0 - b0) % q, (a1 - b1) % q]

def fq2_sqr(a):
    (a0, a1) = a
    return [(a0 * a0 - (a1 * a1 << 1)) % q, (a0 * a1 << 1) % q]

def fq2_sqr_u(a):
    (a0, a1) = a
    return [-(a0 * a1 << 2) % q, (a0 * a0 - (a1 * a1 << 1)) % q]

def fq2_mul_b_u(a, b):
    (a0, a1), (b0, b1) = a, b
    return [-(a0 * b1 + a1 * b0 << 1) % q, (a0 * b0 - (a1 * b1 << 1)) % q]

def fq2_mul(a, b):
    if isinstance(b, int):
        a0, a1 = a
        return [a0 << 1, a1 << 1] if b == 2 else [a0 * b % q, a1 * b % q]
    (a0, a1), (b0, b1) = a, b
    a0b0, a1b1 = a0 * b0, a1 * b1
    return [(a0b0 - (a1b1 << 1)) % q, ((a0 + a1) * (b0 + b1) - (a0b0 + a1b1)) % q]

def fq2_inv(a):
    (a0, a1) = a
    if not a0:
        return [0, -mod_inv(a1 << 1)]
    if not a1:
        return [mod_inv(a0), 0]
    k = mod_inv(a0 * a0 + (a1 * a1 << 1))
    return [a0 * k % q, -a1 * k % q]

def fq2_div(a, b):
    if isinstance(b, int):
        other_inv = mod_inv(b)
        return [c * other_inv % q for c in a]
    return fq2_mul(a, fq2_inv(b))

def fq2_pow(a, b):
    if not b:
        return [1, 0]
    t = a
    for ri in bin(b)[3:]:
        t = fq2_mul(fq2_sqr(t), a) if ri == '1' else fq2_sqr(t)
    return t

def fq2_sqrt(a):
    a0, a1 = a
    U = (a0 * a0 + 2 * a1 * a1) % q
    w1 = fq_sqrt(U)
    if w1 is None:
        return None
    w2 = q - w1
    for w in (w1, w2):
        V = ((a0 + w) * _2_inv) % q
        y = fq_sqrt(V)
        if y is None:
            continue
        b1 = (a1 * mod_inv(2 * y)) % q
        b0 = y
        return [b0, b1]
    return None

def fqn_conjugate(a):
    (a0, a1) = a
    return [a0, fqn_neg(a1)]

def fqn_neg(a):
    if isinstance(a, int):
        return q-a
    return [fqn_neg(c) for c in a]

def fqn_etob(a):
    if isinstance(a, int):
        return a.to_bytes(32, 'big')
    return b''.join(fqn_etob(c) for c in a[::-1])

def fqn_btoe(b, types):
    if types == 1:
        return int.from_bytes(b, 'big')
    k = 4 if types == 12 else (2 if types == 4 else 1)
    return [fqn_btoe(b[i*k*32:(i+1)*k*32],k) for i in range(0, 3 if types == 12 else 2)][::-1]

def fq4_add(a, b):
    if not a:
        return b
    if not b:
        return a
    (a0, a1), (b0, b1) = a, b
    return [fq2_add(a0, b0), fq2_add(a1, b1)]

def fq4_sub(a, b):
    if not a:
        return fqn_neg(b)
    if not b:
        return a
    (a0, a1), (b0, b1) = a, b
    return [fq2_sub(a0, b0), fq2_sub(a1, b1)]

def fq4_sqr(a):
    if not a:
        return []
    (a0, a1) = a
    return [fq2_add(fq2_sqr(a0), fq2_sqr_u(a1)), fq2_mul(a0, fq2_mul(a1, 2))]

def fq4_sqr_v(a):
    if not a:
        return []
    (a0, a1) = a
    return [fq2_mul(fq2_mul_b_u(a0, a1), 2), fq2_add(fq2_sqr(a0), fq2_sqr_u(a1))]

def fq4_pow(a, b):
    if not b:
        return [[1, 0], [0, 0]]
    t = a
    for ri in bin(b)[3:]:
        t = fq4_mul(fq4_sqr2(t), a) if ri == '1' else fq4_sqr2(t)
    return t

def fq4_mul_b_v(a, b):
    if not a or not b:
        return []
    (a0, a1), (b0, b1) = a, b
    return [fq2_add(fq2_mul_b_u(a0, b1), fq2_mul_b_u(a1, b0)), fq2_add(fq2_mul(a0, b0), fq2_mul_b_u(a1, b1))]

def fq4_mul(a, b):
    if not a:
        return []
    if isinstance(b, int):
        (a0, a1) = a
        return [fq2_mul(a0, b), fq2_mul(a1, b)]
    if not b:
        return []
    (a0, a1), (b0, b1) = a, b
    return [fq2_add(fq2_mul(a0, b0), fq2_mul_b_u(a1, b1)), fq2_add(fq2_mul(a0, b1), fq2_mul(a1, b0))]

def fq4_inv(a):
    if not a:
        return []
    (a0, a1) = a
    k = fq2_inv(fq2_sub(fq2_sqr_u(a1), fq2_sqr(a0)))
    return [fq2_mul(fqn_neg(a0), k), fq2_mul(a1, k)]

def fq12_add(a, b):
    (a0, a1, a2), (b0, b1, b2) = a, b
    return [fq4_add(a0, b0), fq4_add(a1, b1),fq4_add(a2, b2)]

def fq12_sub(a, b):
    (a0, a1, a2), (b0, b1, b2) = a, b
    return [fq4_sub(a0, b0), fq4_sub(a1, b1),fq4_sub(a2, b2)]

def fq12_sqr(a):
    (a0, a1, a2) = a
    return [fq4_add(fq4_sqr(a0), fq4_mul(fq4_mul_b_v(a1,a2), 2)), fq4_add(fq4_mul(a0, fq4_mul(a1, 2)), fq4_sqr_v(a2)), fq4_add(fq4_mul(a0, fq4_mul(a2, 2)), fq4_sqr(a1))]

def fq12_mul(a, b):
    (a0, a1, a2), (b0, b1, b2) = a, b
    return [fq4_add(fq4_add(fq4_mul(a0, b0), fq4_mul_b_v(a1, b2)), fq4_mul_b_v(a2, b1)), fq4_add(fq4_add(fq4_mul(a0, b1), fq4_mul(a1, b0)), fq4_mul_b_v(a2, b2)),
                    fq4_add(fq4_add(fq4_mul(a0, b2), fq4_mul(a1, b1)), fq4_mul(a2, b0))]

def fq12_sqr2(a):
    a, b, c = a
    a2, b2, c2v = fq4_sqr(a), fq4_sqr(b), fq4_sqr_v(c)
    return [fq4_add(a2, fq4_mul(fq4_sub(a2, fqn_conjugate(a)), 2)), fq4_add(c2v, fq4_mul(fq4_add(c2v, fqn_conjugate(b)), 2)), fq4_add(b2, fq4_mul(fq4_sub(b2, fqn_conjugate(c)), 2))]

def fq12_pow(a, b):
    if not b:
        return [[[1,0],[0,0]],[],[]]
    t = a
    for ri in bin(b)[3:]:
        t = fq12_mul(fq12_sqr2(t), a) if ri == '1' else fq12_sqr2(t)
    return t

def fq12_pow_t(a):
    c, _inv = a, fq12_frobenius6(a)
    for ti in t_NAF:
        c = fq12_sqr2(c)
        if ti == '1':
            c = fq12_mul(c, a)
        elif ti == '2':
            c = fq12_mul(c, _inv)
    return c

def fq12_inv(a):
    (a0, a1, a2) = a
    a0_2, a1_2 = fq4_sqr(a0), fq4_sqr(a1)
    if not a2:
        k = fq4_inv((fq4_add(fq4_mul(a0, a0_2), fq4_mul_b_v(a1, a1_2))))
        return [fq4_mul(a0_2, k), fq4_mul(fq4_mul(fqn_neg(a0), a1), k), fq4_mul(a1_2, k)]
    t0, t1, t2 = fq4_sub(a1_2, fq4_mul(a0, a2)), fq4_sub(fq4_mul(a0, a1), fq4_sqr_v(a2)), fq4_sub(a0_2, fq4_mul_b_v(a1, a2))
    t3 = fq4_mul(a2, fq4_inv(fq4_sub(fq4_sqr(t1), fq4_mul(t0, t2))))
    return [fq4_mul(t2, t3), fq4_mul(fqn_neg(t1), t3), fq4_mul(t0, t3)]

def fq12_frobenius(a):
    (a0, a1), (b0, b1), (c0, c1) = a
    a = [fqn_conjugate(a0), fq2_mul(fqn_conjugate(a1), alpha3)]
    b = [fq2_mul(fqn_conjugate(b0), alpha1), fq2_mul(fqn_conjugate(b1), alpha4)]
    c = [fq2_mul(fqn_conjugate(c0), alpha2), fq2_mul(fqn_conjugate(c1), alpha5)]
    return [a, b, c]

def fq12_frobenius2(a):
    a, b, c = a
    return [fqn_conjugate(a), fq4_mul(fqn_conjugate(b), alpha2), fq4_mul(fqn_conjugate(c), alpha4)]

def fq12_frobenius3(a):
    (a0, a1), (b0, b1), (c0, c1) = a
    a = [fqn_conjugate(a0), fq2_mul(fqn_neg(fqn_conjugate(a1)), alpha3)]
    b = [fq2_mul(fqn_conjugate(b0), alpha3), fqn_conjugate(b1)]
    c = [fqn_neg(fqn_conjugate(c0)), fq2_mul(fqn_conjugate(c1), alpha3)]
    return [a, b, c]

def fq12_frobenius6(a):
    a, b, c = a
    return [fqn_conjugate(a), fqn_neg(fqn_conjugate(b)), fqn_conjugate(c)]

def point_neg(pt):
    return (pt[0], -pt[1], pt[2])

def point_double(pt):
    x, y, z = pt
    T1, _y2 = (x * x * 3) % q, (y * y) % q
    T2, T3 = (x * _y2 * 4) % q, (_y2 * _y2 * 8) % q
    x3 = (T1 * T1 - T2 * 2) % q
    y3 = (T1 * (T2 - x3) - T3) % q
    z3 = (y * z * 2) % q
    return (x3, y3, z3)

def point_add(pt1, pt2):
    if not pt1[2]:
        return pt2
    if not pt2[2]:
        return pt1
    (x1, y1, z1), (x2, y2, z2) = pt1, pt2
    z1_2, z2_2 = (z1 * z1) % q, (z2 * z2) % q
    T1, T2 = (x1 * z2_2) % q, (x2 * z1_2) % q
    T3, T4, T5 = (T1 - T2) % q, (y1 * z2_2 * z2) % q, (y2 * z1_2 * z1) % q
    T6, T7, T3_2 = (T4 - T5) % q, (T1 + T2) % q, (T3 * T3) % q
    T8, T9 = (T4 + T5) % q, (T7 * T3_2) % q
    x3 = (T6 * T6 - T9) % q
    T10 = (T9 - x3 * 2) % q
    y3 = ((T10 * T6 - T8 * T3_2 * T3) * _2_inv) % q
    z3 = (z1 * z2 * T3) % q
    return (x3, y3, z3)

def naive_ptmul(pt, n):
    if n in (0, 1):
        return pt if n else (1, 1, 0)
    Q = pt
    for i in bin(n)[3:]:
        Q = point_add(point_double(Q), pt) if i == '1' else point_double(Q)
    return Q

def point_mul(pt, n):
    k = bin(n)[2:]
    l, r = len(k), 5
    if r >= l:
        return naive_ptmul(pt, n)
    P_ = {1: pt, 2: point_double(pt)}
    for i in range(1, 1 << (r - 1)):
        P_[(i << 1) + 1] = point_add(P_[(i << 1) - 1], P_[2])
    t = r
    while k[t - 1] != '1':
        t -= 1
    hj = int(k[:t], 2)
    Q, j = P_[hj], t
    while j < l:
        if k[j] == '0':
            Q = point_double(Q)
            j += 1
        else:
            t = min(r, l - j)
            while k[j + t - 1] != '1':
                t -= 1
            hj = int(k[j:j + t], 2)
            Q = point_add(naive_ptmul(Q, 1 << t), P_[hj])
            j += t
    return Q

def point_normalize(pt):
    x, y, z = pt
    if z != 1:
        z_inv = mod_inv(z)
        z_inv_2 = (z_inv * z_inv) % q
        x, y = (x * z_inv_2) % q, (y * z_inv_2 * z_inv) % q
    return (x, y)

def point_is_oncurve(pt):
    x, y, z = pt
    return (y * y) % q == ((x * x * x) + _b1 * z ** 6) % q

def point_tob(pt, mode=default_pcmode):
    pt = point_normalize(pt)
    x, y = pt
    if mode == 2:
        if y & 0x1:
            return b'\x03' + fqn_etob(x)
        else:
            return b'\x02' + fqn_etob(x)
    elif mode == 3:
        if y & 0x1:
            return b'\x07' + fqn_etob(x) + fqn_etob(y)
        else:
            return b'\x06' + fqn_etob(x) + fqn_etob(y)
    elif mode == 1:
        return b'\x04' + fqn_etob(x) + fqn_etob(y)
    else:
        return False

def point_fromb(pb):
    mode = pb[0]
    point = pb[1:]
    x = fqn_btoe(point[:32], 1)
    if mode == 0x04 or mode == 0x06 or mode == 0x07:
        return (x, fqn_btoe(point[32:], 1), 1)
    elif mode == 0x02 or mode == 0x03:
        y = fq_sqrt(((x * x * x) + _b1) % q)
        if y is None:
            return False
        ylsb = y & 0x1
        if mode == 0x02 and ylsb or mode == 0x03 and not ylsb:
            return (x, q - y, 1)
        return (x, y, 1)
    else:
        return False

def point2_neg(pt):
    return (pt[0], fqn_neg(pt[1]), pt[2])

def point2_double(pt):
    x, y, z = pt
    T1, _y2 = fq2_mul(fq2_sqr(x), 3), fq2_sqr(y)
    T2, T3 = fq2_mul(x, fq2_mul(_y2, 4)), fq2_mul(fq2_sqr(_y2), 8)
    x3 = fq2_sub(fq2_sqr(T1), fq2_mul(T2, 2))
    y3 = fq2_sub(fq2_mul(T1, fq2_sub(T2, x3)), T3)
    z3 = fq2_mul(fq2_mul(y, z), 2)
    return (x3, y3, z3)

def point2_add(pt1, pt2):
    if not pt1[2]:
        return pt2
    if not pt2[2]:
        return pt1
    (x1, y1, z1), (x2, y2, z2) = pt1, pt2
    z1_2, z2_2 = fq2_sqr(z1), fq2_sqr(z2)
    T1, T2 = fq2_mul(x1, z2_2), fq2_mul(x2, z1_2)
    T3, T4, T5 = fq2_sub(T1, T2), fq2_mul(fq2_mul(y1, z2_2), z2), fq2_mul(fq2_mul(y2, z1_2), z1)
    T6, T7, T3_2 = fq2_sub(T4, T5), fq2_add(T1, T2), fq2_sqr(T3)
    T8, T9 = fq2_add(T4, T5), fq2_mul(T7, T3_2)
    x3 = fq2_sub(fq2_sqr(T6), T9)
    T10 = fq2_sub(T9, fq2_mul(x3, 2))
    y3 = fq2_mul(fq2_sub(fq2_mul(T10, T6), fq2_mul(fq2_mul(T8, T3_2), T3)), _2_inv)
    z3 = fq2_mul(fq2_mul(z1, z2), T3)
    return (x3, y3, z3)

def naive_pt2mul(pt, n):
    if n in (0, 1):
        return pt if n else (1, 1, 0)
    Q = pt
    for i in bin(n)[3:]:
        Q = point2_add(point2_double(Q), pt) if i == '1' else point2_double(Q)
    return Q

def point2_mul(pt, n):
    k = bin(n)[2:]
    l, r = len(k), 5
    if r >= l:
        return naive_pt2mul(pt, n)
    P_ = {1: pt, 2: point2_double(pt)}
    for i in range(1, 1 << (r - 1)):
        P_[(i << 1) + 1] = point2_add(P_[(i << 1) - 1], P_[2])
    t = r
    while k[t - 1] != '1':
        t -= 1
    hj = int(k[:t], 2)
    Q, j = P_[hj], t
    while j < l:
        if k[j] == '0':
            Q = point2_double(Q)
            j += 1
        else:
            t = min(r, l - j)
            while k[j + t - 1] != '1':
                t -= 1
            hj = int(k[j:j + t], 2)
            Q = point2_add(naive_pt2mul(Q, 1 << t), P_[hj])
            j += t
    return Q

def point2_normalize(pt):
    x, y, z = pt
    if z != 1:
        z_inv = fq2_inv(z)
        z_inv_2 = fq2_sqr(z_inv)
        x, y = fq2_mul(x, z_inv_2), fq2_mul(fq2_mul(y, z_inv_2), z_inv)
    return (x, y)

def point2_tob(pt, mode=default_pcmode):
    pt = point2_normalize(pt)
    x, y = pt
    if mode == 2:
        if y[0] & 0x1:
            return b'\x03' + fqn_etob(x)
        else:
            return b'\x02' + fqn_etob(x)
    elif mode == 3:
        if y[0] & 0x1:
            return b'\x07' + fqn_etob(x) + fqn_etob(y)
        else:
            return b'\x06' + fqn_etob(x) + fqn_etob(y)
    elif mode == 1:
        return b'\x04' + fqn_etob(x) + fqn_etob(y)
    else:
        return False

def point2_fromb(pb):
    mode = pb[0]
    point = pb[1:]
    x = fqn_btoe(point[:64], 2)
    if mode == 0x04 or mode == 0x06 or mode == 0x07:
        return (x, fqn_btoe(point[64:], 2), [1,0])
    elif mode == 0x02 or mode == 0x03:
        y = fq2_sqrt(fq2_add(fq2_pow(x, 3), _b2))
        if y is None:
            return False
        ylsb = y[0] & 0x1
        if mode == 0x02 and ylsb or mode == 0x03 and not ylsb:
            return (x, fqn_neg(y), [1,0])
        return (x, y, [1,0])
    else:
        return False

def point2_is_oncurve(pt):
    x, y, z = pt
    return fq2_sqr(y) == fq2_add(fq2_pow(x, 3), fq2_mul(_b2, fq2_pow(z, 6)))

def point2_frobenius(pt):
    x, y, z = pt
    return [fqn_conjugate(x), fqn_conjugate(y), fq2_mul(fqn_conjugate(z), alpha1)]

def point2_frobenius2_neg(pt):
    x, y, z = pt
    return [x, fqn_neg(y), fq2_mul(z, alpha2)]

def g(T, Q, P=None):
    if P:
        (xT, yT, zT), (xQ, yQ, zQ), (xP, yP) = T, Q, P
        zT_2, zQ_2 = fq2_sqr(zT), fq2_sqr(zQ)
        zQ_3, t1 = fq2_mul(zQ, zQ_2), fq2_mul(fq2_mul(fq2_sub(fq2_mul(xT, zQ_2), fq2_mul(xQ, zT_2)), zT), zQ)
        b1, t2 = fq2_mul(t1, zQ_3), fq2_mul(fq2_sub(fq2_mul(yT, zQ_3), fq2_mul(fq2_mul(yQ, zT), zT_2)), zQ)
        a0, a4 = fq2_sub(fq2_mul(t1, yQ), fq2_mul(t2, xQ)), fq2_mul(fq2_mul(t2 , zQ_2), xP)
    else:
        (xT, yT, zT), (xP, yP) = T, Q
        zT_2, t1 = fq2_sqr(zT), fq2_mul(fq2_sqr(xT), _3div2)
        b1, a0, a4 = fq2_mul(fq2_mul(zT, zT_2), yT), fq2_sub(fq2_sqr(yT), fq2_mul(t1, xT)), fq2_mul(fq2_mul(t1, zT_2), xP)
    return [[a0, fq2_mul(fqn_neg(b1), yP)], [], [a4, [0, 0]]]

def final_exp(f):
    m = fq12_mul(fq12_frobenius6(f), fq12_inv(f))
    s = fq12_mul(fq12_frobenius2(m), m)
    s_6t = fq12_pow(fq12_pow_t(s), 6)
    s_6t2, s_12t = fq12_pow_t(s_6t), fq12_sqr2(s_6t)
    s_6t3, s_12t2, s_18t = fq12_pow_t(s_6t2), fq12_sqr2(s_6t2), fq12_mul(s_6t, s_12t)
    s_36t3, s_18t2, a2 = fq12_pow(s_6t3, 6), fq12_mul(s_6t2, s_12t2), fq12_mul(s_6t2, s)
    s_30t2, a1 = fq12_mul(s_12t2, s_18t2), fq12_mul(fq12_frobenius6(fq12_mul(fq12_mul(s_36t3, s_18t2), s_12t)), s)
    a0 = fq12_frobenius6(fq12_mul(fq12_mul(fq12_mul(s_36t3, s_30t2), s_18t), fq12_sqr2(s)))
    return fq12_mul(fq12_mul(fq12_mul(fq12_frobenius3(s), fq12_frobenius2(a2)), fq12_frobenius(a1)), a0)

def e(P, Q):
    T, nQ, f, P_xy = Q, point2_neg(Q), [[[1,0],[0,0]],[],[]], point_normalize(P)
    for ai in R_ate_a_NAF:
        f, T = fq12_mul(fq12_sqr(f), g(T, P_xy)), point2_double(T)
        if ai == '1':
            f, T = fq12_mul(f, g(T, Q, P_xy)), point2_add(T, Q)
        elif ai == '2':
            f, T = fq12_mul(f, g(T, nQ, P_xy)), point2_add(T, nQ)
    Q1, nQ2 = point2_frobenius(Q), point2_frobenius2_neg(Q)
    return final_exp(fq12_mul(fq12_mul(f, g(T, Q1, P_xy)), g(point2_add(T, Q1), nQ2, P_xy)))

def default_hash(inp):
    ctx = hashlib.new('sm3')
    ctx.update(inp)
    return ctx.digest()

def utils_hash(prefix, Z, hash_fn=default_hash):
    count, tail = divmod(hlen, digest_size)
    count, tail = int(count),int(tail)
    if count + (tail > 0) > 0xffffffff:
        return False
    Z = prefix + Z
    Ha = bytearray()
    for ct in range(1, count + 1):
        Ha.extend(hash_fn(Z + ct.to_bytes(4, "big")))
    if tail > 0:
        Ha.extend(hash_fn(Z + (ct + 1).to_bytes(4, "big"))[:tail])
    h = int.from_bytes(bytes(Ha), 'big') % (N - 1)
    return h + 1

def key_derivation_func(Z, klen, hash_fn=default_hash):
    count, tail = divmod(klen, digest_size)
    if count + (tail > 0) > 0xffffffff:
        return False
    K = bytearray()
    for ct in range(1, count + 1):
        K.extend(hash_fn(Z + ct.to_bytes(4, "big")))
    if tail > 0:
        K.extend(hash_fn(Z + (count + 1).to_bytes(4, "big"))[:tail])
    return bytes(K)
# Generate the key for PKG with reject sample.
# input P1 for crypt and P2 for sign.
def sm9_setup(sign=True):
    msk = 0
    G = P2 if sign else P1
    mul = point2_mul if sign else point_mul
    p2b = point2_tob if sign else point_tob
    while not 1 < msk < N - 1:
        msk = randbits(256)
    mpk = mul(G, msk)
    return p2b(mpk), fqn_etob(msk)

def sm9_extract(hid, msk, uid, sign=True):
    G = P1 if sign else P2
    mul = point_mul if sign else point2_mul
    p2b = point_tob if sign else point2_tob
    msk = fqn_btoe(msk, 1)
    t1 = (utils_hash(b'\x01', uid + hid) + msk) % N
    if not t1:
        return False
    t2 = (msk * mod_inv(t1, N)) % N
    sk = mul(G, t2)
    return p2b(sk)

def sm9_sign(msg, mpk, sk):
    mpk = point2_fromb(mpk)
    sk = point_fromb(sk)
    g = e(P1, mpk)
    while True:
        r = randbits(256)
        if not 1 < r < N - 1:
            continue
        w = fq12_pow(g, r)
        h = utils_hash(b'\x02', msg + fqn_etob(w))
        l = (r - h) % N
        if not l:
            continue
        S = point_mul(sk, l)
        return fqn_etob(h), point_tob(S)

def sm9_verify(msg, h, S, hid, mpk, uid):
    h = fqn_btoe(h, 1)
    S = point_fromb(S)
    mpk = point2_fromb(mpk)
    if h < 1 or h > N:
        return False
    if not point_is_oncurve(S):
        return False
    g = e(P1, mpk)
    t = fq12_pow(g, h)
    h1 = utils_hash(b'\x01', uid + hid)
    P = point2_add(point2_mul(P2, h1), mpk)
    u = e(S, P)
    w = fq12_mul(u, t)
    hp = utils_hash(b'\x02', msg + fqn_etob(w))
    if hp != h:
        return False
    return True

def sm9_begin_key_exchange(hid, mpk, uid):
    mpk = point_fromb(mpk)
    Q = point_add(point_mul(P1, utils_hash(b'\x01', uid + hid)), mpk)
    r = 0
    while not 1 < r < N - 1:
        r = randbits(256)
    R = point_mul(Q, r)
    return r, point_tob(R)

def sm9_get_secret_data(mpk, r, R, sk):
    if not point_is_oncurve(R):
        return False
    g1 = fq12_pow(e(mpk, P2), r)
    g2 = e(R, sk)
    g3 = fq12_pow(g2, r)
    return g1, g2, g3

def sm9_generate_skey(klen, g1, g2, g3, uid_init, R_init, uid_resp, R_resp):
    Z = bytearray()
    Z.extend(uid_init)
    Z.extend(uid_resp)
    Z.extend(fqn_etob(R_init[0]))
    Z.extend(fqn_etob(R_init[1]))
    Z.extend(fqn_etob(R_resp[0]))
    Z.extend(fqn_etob(R_resp[1]))
    Z.extend(fqn_etob(g1))
    Z.extend(fqn_etob(g2))
    Z.extend(fqn_etob(g3))
    return key_derivation_func(bytes(Z), klen)

def sm9_end_key_exchange(mpk, sk, uid_A, klen, r, R, uid_B, R2, initiator=True):
    R = point_fromb(R)
    R2 = point_fromb(R2)
    mpk = point_fromb(mpk)
    sk = point2_fromb(sk)
    g1, g2, g3 = sm9_get_secret_data(mpk, r, R2, sk)
    if initiator:
        return sm9_generate_skey(klen, g1, g2, g3, uid_A, R, uid_B, R2)
    else:
        return sm9_generate_skey(klen, g2, g1, g3, uid_B, R2, uid_A, R)

def sm9_encapsulate(hid, mpk, klen, uid):
    mpk = point_fromb(mpk)
    Q = point_add(point_mul(P1, utils_hash(b'\x01', uid + hid)), mpk)
    while True:
        r = randbits(256)
        if not 1 < r < N - 1:
            continue
        C = point_mul(Q, r)
        g = e(mpk, P2)
        w = fq12_pow(g, r)
        Cn = point_normalize(C)
        Z = bytearray()
        Z.extend(fqn_etob(Cn[0]))
        Z.extend(fqn_etob(Cn[1]))
        Z.extend(fqn_etob(w))
        Z.extend(uid)
        K = key_derivation_func(Z, klen)
        if not any(K):
            continue
        return K, point_tob(C)

def sm9_decapsulate(C, klen, sk, uid):
    C = point_fromb(C)
    sk = point2_fromb(sk)
    if not point_is_oncurve(C):
        return False
    w = e(C, sk)
    Z = bytearray()
    Z.extend(fqn_etob(C[0]))
    Z.extend(fqn_etob(C[1]))
    Z.extend(fqn_etob(w))
    Z.extend(uid)
    K = key_derivation_func(Z, klen)
    if not any(K):
        return False
    return K
    
def sm9_encrypt(hid, mpk, plain, uid, mac_klen):
    mlen = len(plain)
    K, C1 = sm9_encapsulate(hid, mpk, mlen + mac_klen, uid)
    K1, K2 = K[:mlen], K[mlen:]
    C2 = bytes(map(lambda b1, b2: b1 ^ b2, plain, K1))
    C3 = default_hash(C2 + K2)[:mac_klen]
    return C1 + C3 + C2

def sm9_decrypt(C, sk, uid, mac_klen):
    mode = C[0]
    if mode in (0x02, 0x03):
        C1_length = 33
    elif mode in (0x04, 0x06, 0x07):
        C1_length = 65
    else:
        return False
    C1 = C[:C1_length]
    C3 = C[C1_length:C1_length+mac_klen]
    C2 = C[C1_length+mac_klen:]
    mlen = len(C2)
    K = sm9_decapsulate(C1, mlen + mac_klen, sk, uid)
    K1, K2 = K[:mlen], K[mlen:]
    plain = bytes(map(lambda b1, b2: b1 ^ b2, C2, K1))
    u = default_hash(C2 + K2)[:mac_klen]
    if u != C3:
        return False
    return plain

if __name__ == '__main__':
    mpk,msk = sm9_setup()
    sk = sm9_extract(b'\x01', msk, b'Alice')
    h, S = sm9_sign(b'', mpk, sk)
    print('signature',sm9_verify(b'', h, S, b'\x01', mpk, b'Alice'))
    mpk,msk = sm9_setup(False)
    sk = sm9_extract(b'\x03', msk, b'Alice', False)
    K, C = sm9_encapsulate(b'\x03', mpk, 32, b'Alice')
    Kp = sm9_decapsulate(C, 32, sk, b'Alice')
    print('en/decaps',K == Kp)
    plain = b'Chinese IBE standard'
    C = sm9_encrypt(b'\x03', mpk, plain, b'Alice', 16)
    plainp = sm9_decrypt(C, sk, b'Alice', 16)
    print('en/decrypt',plainp == plain)
    sk = sm9_extract(b'\x02', msk, b'Alice', False)
    skb = sm9_extract(b'\x02', msk, b'Bob', False)
    ra, Ra = sm9_begin_key_exchange(b'\x02', mpk, b'Bob')
    rb, Rb = sm9_begin_key_exchange(b'\x02', mpk, b'Alice')
    ka = sm9_end_key_exchange(mpk, sk, b'Alice', 32, ra, Ra, b'Bob', Rb)
    kb = sm9_end_key_exchange(mpk, skb, b'Bob', 32, rb, Rb, b'Alice', Ra, False)
    print('key exchange',ka == kb)
