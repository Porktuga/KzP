import sympy as sp

# 1. Definicja symboli
x = sp.Symbol('x', real=True)
a = sp.Symbol('a', real=True, positive=True)
h = sp.Symbol('hbar', real=True, positive=True)
n = 3  # Ustalony stan n=3

# 2. Funkcja falowa i operatory
psi = sp.sqrt(2/a) * sp.sin(n * sp.pi * x / a)

# Operatory pędu
p_psi = -sp.I * h * sp.diff(psi, x)
p2_psi = -h**2 * sp.diff(psi, x, 2)

# 3. Obliczenia statystyczne
# Położenie
x_mean = sp.integrate(psi * x * psi, (x, 0, a))
x2_mean = sp.integrate(psi * x**2 * psi, (x, 0, a))
sigma_x = sp.sqrt(x2_mean - x_mean**2)

# Pęd
p_mean = sp.integrate(psi * p_psi, (x, 0, a))
p2_mean = sp.integrate(psi * p2_psi, (x, 0, a))
sigma_p = sp.sqrt(p2_mean - p_mean**2)

# 4. Weryfikacja zasady Heisenberga
iloczyn = sp.simplify(sigma_x * sigma_p)
warunek = iloczyn >= h/2

# Wynik w terminalu, zasada nieznaczoności Heisenberga jest prawdziwa
print(warunek.subs({h: 1, a: 1}))
