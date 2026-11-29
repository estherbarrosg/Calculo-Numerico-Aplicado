"""
problema_vibracao.py

Sistema físico do PPC2 (definido na APC2): duas massas ligadas a uma parede por
molas e amortecedores, com N = 2 graus de liberdade.

          parede --[k1,c1]-- massa 1 --[k2,c2]-- massa 2 --[k3,c3]-- (livre)

A equação do movimento é M x'' + C x' + K x = 0. Com x(t) = phi * exp(lambda*t),
os valores de lambda são as raízes do polinômio característico

    P(lambda) = det(lambda^2 M + lambda C + K) = 0,

de ordem 2N = 4. Este arquivo monta as matrizes, expande o determinante e
reúne os polinômios usados na validação do método. Nenhum método numérico de
busca de raízes aparece aqui.

Funções para uso externo:
    matrizes_do_sistema(...)     monta M, C e K a partir dos parâmetros físicos
    polinomio_caracteristico(...) expande det(lambda^2 M + lambda C + K) (N = 2)
    razao_modal(...)             relação phi2/phi1 do modo associado a um autovalor
"""

from polinomios import multiplicar_polinomios, somar_polinomios

# Parâmetros físicos propostos na APC2 (unidades consistentes, ex.: SI)
massas = (1.0, 1.0)                     # m1, m2
amortecimentos = (3.0, 1.0, 0.0)        # c1 (parede-massa 1), c2 (massa 1-massa 2), c3 (massa 2-livre)
rigidezes = (15.0, 5.0, 0.0)            # k1 (parede-massa 1), k2 (massa 1-massa 2), k3 (massa 2-livre)

# Polinômio característico obtido à mão na APC2: P(l) = l^4 + 5 l^3 + 28 l^2 + 30 l + 75
coeficientes_apc2 = [1.0, 5.0, 28.0, 30.0, 75.0]

# Polinômio de validação (item 2 do enunciado): raízes previamente conhecidas
raizes_validacao_7a_ordem = [0.0, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0]


def matrizes_do_sistema(massa, amortecimento, rigidez):
    """
    Monta as matrizes globais M, C e K (2 x 2, listas de listas) de duas massas em série.

    Entradas:
        massa          : (m1, m2)
        amortecimento  : (c1, c2, c3)
        rigidez        : (k1, k2, k3)

    Saída:
        matriz_massa, matriz_amortecimento, matriz_rigidez
    """
    m1, m2 = massa
    c1, c2, c3 = amortecimento
    k1, k2, k3 = rigidez
    matriz_massa = [[m1, 0.0], [0.0, m2]]
    matriz_amortecimento = [[c1 + c2, -c2], [-c2, c2 + c3]]
    matriz_rigidez = [[k1 + k2, -k2], [-k2, k2 + k3]]
    return matriz_massa, matriz_amortecimento, matriz_rigidez


def elemento_da_matriz_dinamica(i, j, matriz_massa, matriz_amortecimento, matriz_rigidez):
    """
    Elemento (i, j) da matriz lambda^2 M + lambda C + K, como polinômio em lambda:
    [M_ij, C_ij, K_ij] (coeficientes em ordem decrescente de grau).
    """
    return [matriz_massa[i][j], matriz_amortecimento[i][j], matriz_rigidez[i][j]]


def polinomio_caracteristico(matriz_massa, matriz_amortecimento, matriz_rigidez):
    """
    Expande det(lambda^2 M + lambda C + K) para N = 2:

        det = A11 * A22 - A12 * A21,

    em que cada A_ij é um polinômio de grau 2 em lambda. O resultado tem grau 4.
    """
    a11 = elemento_da_matriz_dinamica(0, 0, matriz_massa, matriz_amortecimento, matriz_rigidez)
    a12 = elemento_da_matriz_dinamica(0, 1, matriz_massa, matriz_amortecimento, matriz_rigidez)
    a21 = elemento_da_matriz_dinamica(1, 0, matriz_massa, matriz_amortecimento, matriz_rigidez)
    a22 = elemento_da_matriz_dinamica(1, 1, matriz_massa, matriz_amortecimento, matriz_rigidez)
    return somar_polinomios(multiplicar_polinomios(a11, a22),
                            multiplicar_polinomios(a12, a21), sinal=-1.0)


def razao_modal(autovalor, matriz_massa, matriz_amortecimento, matriz_rigidez):
    """
    Razão phi2/phi1 entre as amplitudes (complexas) das duas massas no modo
    associado ao autovalor. Vem da primeira linha de (lambda^2 M + lambda C + K) phi = 0:

        A11 * phi1 + A12 * phi2 = 0   =>   phi2/phi1 = -A11 / A12.

    O módulo diz quanto a massa 2 se move em relação à massa 1; o argumento,
    a defasagem entre elas.
    """
    a11 = (matriz_massa[0][0] * autovalor ** 2 + matriz_amortecimento[0][0] * autovalor
           + matriz_rigidez[0][0])
    a12 = (matriz_massa[0][1] * autovalor ** 2 + matriz_amortecimento[0][1] * autovalor
           + matriz_rigidez[0][1])
    return -a11 / a12
