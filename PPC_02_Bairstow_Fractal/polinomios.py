"""
polinomios.py

Operações básicas com polinômios, usadas para montar os polinômios de teste e
conferir os resultados do método de Bairstow.

Convenção em todo o projeto: um polinômio é uma lista de coeficientes em ordem
DECRESCENTE de grau,

    [a_n, a_(n-1), ..., a_1, a_0]  <->  a_n x^n + ... + a_1 x + a_0.

Por exemplo, x^2 - 3x + 2 é [1, -3, 2].

Funções para uso externo:
    multiplicar_polinomios(...)        produto de dois polinômios
    somar_polinomios(...)              soma (ou diferença, com sinal = -1)
    polinomio_a_partir_das_raizes(...) multiplica os monômios (x - raiz)
    avaliar_polinomio(...)             valor de P(x) pela regra de Horner
"""


def multiplicar_polinomios(polinomio_a, polinomio_b):
    """Produto de dois polinômios (convolução dos coeficientes)."""
    produto = [0.0] * (len(polinomio_a) + len(polinomio_b) - 1)
    # Produto de polinômios: cada termo de A multiplica cada termo de B
    for i, coeficiente_a in enumerate(polinomio_a):
        # e o resultado se acumula no coeficiente do grau i + j
        for j, coeficiente_b in enumerate(polinomio_b):
            produto[i + j] += coeficiente_a * coeficiente_b
    return produto


def somar_polinomios(polinomio_a, polinomio_b, sinal=1.0):
    """
    Calcula polinomio_a + sinal * polinomio_b (use sinal = -1 para subtrair).
    Os polinômios podem ter graus diferentes: o menor é completado com zeros
    nas potências mais altas.
    """
    tamanho = max(len(polinomio_a), len(polinomio_b))
    a = [0.0] * (tamanho - len(polinomio_a)) + list(polinomio_a)
    b = [0.0] * (tamanho - len(polinomio_b)) + list(polinomio_b)
    return [coeficiente_a + sinal * coeficiente_b for coeficiente_a, coeficiente_b in zip(a, b)]


def polinomio_a_partir_das_raizes(raizes, tolerancia_imaginaria=1e-12):
    """
    Constrói o polinômio mônico (a_n = 1) cujas raízes são `raizes`, multiplicando
    os monômios (x - raiz) um a um.

    As raízes complexas precisam vir em pares conjugados, para que os
    coeficientes sejam reais. A parte imaginária que sobra por arredondamento é
    descartada; se for maior que `tolerancia_imaginaria`, algo está errado e o
    programa é interrompido com ValueError.
    """
    polinomio = [complex(1.0, 0.0)]
    # Multiplica por (x - raiz) para cada raiz
    for raiz in raizes:
        polinomio = multiplicar_polinomios(polinomio, [1.0, -raiz])
    # Raízes complexas sem o par conjugado dariam coeficientes complexos: recusa
    if max(abs(coeficiente.imag) for coeficiente in polinomio) > tolerancia_imaginaria:
        raise ValueError("As raízes complexas não formam pares conjugados.")
    return [coeficiente.real for coeficiente in polinomio]


def avaliar_polinomio(coeficientes, x):
    """
    Valor de P(x) pela regra de Horner: P = (((a_n x + a_(n-1)) x + ...) x + a_0).
    Aceita x complexo.
    """
    valor = 0.0
    # Método de Horner: avalia o polinômio do coeficiente de maior grau para o de menor
    for coeficiente in coeficientes:
        valor = valor * x + coeficiente
    return valor
