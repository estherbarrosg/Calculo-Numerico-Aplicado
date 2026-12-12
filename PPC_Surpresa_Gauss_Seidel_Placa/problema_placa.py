"""
problema_placa.py

Definição do problema físico do PPC surpresa (Método de Gauss-Seidel):
condução de calor em regime permanente em uma placa quadrada de lado L = 1 m,
sem geração interna. A borda inferior é mantida a 100 °C e as demais bordas
(superior, esquerda e direita) a 20 °C.

A temperatura obedece à equação de Laplace, d2T/dx2 + d2T/dy2 = 0. Com malha
uniforme (dx = dy) e diferenças finitas centrais, cada nó interno vale a média
dos quatro vizinhos:

    T[i,j] = (T[i-1,j] + T[i+1,j] + T[i,j-1] + T[i,j+1]) / 4

Convenção deste código: a temperatura é guardada em temperaturas[j][i], com j
sendo a linha (direção y, j = 0 é a borda inferior) e i a coluna (direção x,
i = 0 é a borda esquerda). Com n nós internos em cada direção, a matriz tem
(n+2) x (n+2) posições, incluindo as bordas, e o espaçamento é h = L/(n+1).

Este arquivo contém SOMENTE o problema (dados e equações), sem nenhum método
numérico.
"""

import math

# ---------------------------------------------------------------------------
# Dados do problema (fornecidos no enunciado)
# ---------------------------------------------------------------------------
lado_placa = 1.0                  # L: lado da placa quadrada [m]
temperatura_inicial = 20.0        # chute inicial de todos os nós [°C]
temperatura_borda_inferior = 100.0   # borda inferior (j = 0) [°C]
temperatura_demais_bordas = 20.0     # bordas superior, esquerda e direita [°C]


def criar_placa(n):
    """
    Cria a malha da placa com as condições de contorno.

    Todos os nós começam a 20 °C. A borda inferior recebe 100 °C nos nós
    i = 1, ..., n; os quatro cantos permanecem a 20 °C e não entram na
    atualização dos nós internos.

    Entrada:
        n : número de nós internos em cada direção

    Saída:
        matriz (n+2) x (n+2) como lista de listas, indexada por [j][i] [°C]
    """
    temperaturas = [[temperatura_inicial for _ in range(n + 2)] for _ in range(n + 2)]
    # Fixa a temperatura de cada nó da borda inferior (as outras bordas começam em zero)
    for i in range(1, n + 1):
        temperaturas[0][i] = temperatura_borda_inferior
    return temperaturas


def temperatura_analitica(x, y, numero_termos):
    """
    Solução analítica da equação de Laplace para este problema (série de Fourier).

    Subtraindo 20 °C de todas as temperaturas, resta uma borda inferior a 80 °C
    e as demais a 0 °C, cuja solução é

        T(x, y) = 20 + soma sobre m ímpar de
                  (320 / (m*pi)) * sen(m*pi*x) * senh(m*pi*(1-y)) / senh(m*pi)

    A razão dos senos hiperbólicos é calculada com exponenciais, na forma
    exp(-a*y) * (1 - exp(-2*a*(1-y))) / (1 - exp(-2*a)) com a = m*pi, para
    evitar números grandes demais.

    Entradas:
        x, y          : posição, com 0 < x < 1 e 0 < y < 1 [m]
        numero_termos : quantidade máxima do índice m da série (usa só os ímpares)

    Saída:
        temperatura [°C]
    """
    soma = 0.0
    # Soma os termos da série de Fourier; só os m ímpares contribuem
    for m in range(1, numero_termos, 2):
        a = m * math.pi
        razao_senos_hiperbolicos = (math.exp(-a * y) * (1.0 - math.exp(-2.0 * a * (1.0 - y)))
                                    / (1.0 - math.exp(-2.0 * a)))
        soma += (320.0 / a) * math.sin(a * x) * razao_senos_hiperbolicos
    return temperatura_demais_bordas + soma
