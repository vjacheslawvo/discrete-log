# Виконав: Войцещук Вячеслав РЕ-61мп
# Лабораторна робота з предмету «Захист даних»
# CodinGame (hard): "Discrete Log Problem"
#
# Задача: за відомими G, H, Q знайти найменше x >= 0, для якого
#         G^x ≡ H (mod Q).
# Перебір x = 0, 1, 2, ... працює за O(Q) і проходить лише перші тести.
# Тут використано алгоритм Поліга–Хеллмана: порядок групи розкладається
# на прості множники, задача розв'язується окремо для кожного множника
# методом "baby-step giant-step" (за O(sqrt(p))), а відповіді склеюються
# китайською теоремою про остачі.

import sys
import random
from math import gcd, isqrt


# ---------- допоміжна арифметика ----------

def is_prime(n):
    """Тест Міллера–Рабіна (детермінований для n < 3.3e24)."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n):
    """Знаходить нетривіальний дільник складеного n (алгоритм Полларда)."""
    if n % 2 == 0:
        return 2
    while True:
        c = random.randrange(1, n)
        f = lambda v: (v * v + c) % n
        x = y = random.randrange(2, n)
        d = 1
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = gcd(abs(x - y), n)
        if d != n:
            return d


def factorize(n, res=None):
    """Розклад n на прості множники: словник {p: степінь}."""
    if res is None:
        res = {}
    if n == 1:
        return res
    if is_prime(n):
        res[n] = res.get(n, 0) + 1
        return res
    d = pollard_rho(n)
    factorize(d, res)
    factorize(n // d, res)
    return res


def phi(n):
    """Функція Ейлера: кількість чисел, взаємно простих з n."""
    result = n
    for p in factorize(n):
        result = result // p * (p - 1)
    return result


def element_order(g, q, group_order):
    """Порядок елемента g: найменше k > 0, для якого g^k ≡ 1 (mod q)."""
    order = group_order
    for p, e in factorize(group_order).items():
        for _ in range(e):
            if pow(g, order // p, q) == 1:
                order //= p
            else:
                break
    return order


# ---------- baby-step giant-step ----------

def bsgs(g, h, q, n):
    """Шукає x з [0, n), для якого g^x ≡ h (mod q). Інакше None.

    x = i*m + j, де m = ceil(sqrt(n)).
    Baby steps:  таблиця g^j для j = 0..m-1.
    Giant steps: h * (g^-m)^i, шукаємо збіг у таблиці.
    Замість n кроків маємо приблизно 2*sqrt(n).
    """
    m = isqrt(n - 1) + 1 if n > 1 else 1
    table = {}
    cur = 1
    for j in range(m):
        table.setdefault(cur, j)
        cur = cur * g % q
    factor = pow(g, -m, q)          # g^(-m) mod q
    gamma = h % q
    for i in range(m):
        if gamma in table:
            return i * m + table[gamma]
        gamma = gamma * factor % q
    return None


# ---------- Поліг–Хеллман ----------

def pohlig_hellman(g, h, q, n):
    """Розв'язує g^x ≡ h (mod q), де n — порядок g. Повертає x mod n або None."""
    residues, moduli = [], []
    for p, e in factorize(n).items():
        pe = p ** e
        # Переходимо в підгрупу порядку p^e
        g_i = pow(g, n // pe, q)
        h_i = pow(h, n // pe, q)
        # Розв'язуємо по цифрах у системі з основою p: x_i = d0 + d1*p + ...
        gamma = pow(g_i, p ** (e - 1), q)        # елемент порядку p
        x_i = 0
        for k in range(e):
            hk = pow(pow(g_i, -x_i, q) * h_i % q, p ** (e - 1 - k), q)
            d = bsgs(gamma, hk, q, p)
            if d is None:
                return None
            x_i += d * p ** k
        residues.append(x_i)
        moduli.append(pe)
    # Китайська теорема про остачі
    x, m = 0, 1
    for r, mod in zip(residues, moduli):
        t = (r - x) * pow(m, -1, mod) % mod
        x += m * t
        m *= mod
    return x % n


def discrete_log(g, h, q):
    """Найменше x >= 0 з g^x ≡ h (mod q), або None, якщо розв'язку нема."""
    g %= q
    h %= q
    if q == 1:
        return 0
    if h == 1 % q:
        return 0
    if gcd(g, q) != 1:
        # Рідкісний випадок: g не оборотний — просто перебір
        cur = 1
        for x in range(q + 1):
            if cur == h:
                return x
            cur = cur * g % q
        return None
    n = element_order(g, q, q - 1 if is_prime(q) else phi(q))
    x = pohlig_hellman(g, h, q, n)
    if x is not None and pow(g, x, q) == h:
        return x
    return None


def main():
    if sys.stdin.isatty():
        print("Введіть G H Q (через пробіл або з нового рядка):", file=sys.stderr)
    nums = list(map(int, sys.stdin.read().split()))
    g, h, q = nums[0], nums[1], nums[2]
    x = discrete_log(g, h, q)
    print(x if x is not None else -1)


if __name__ == "__main__":
    main()
