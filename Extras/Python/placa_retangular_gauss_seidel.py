# -*- coding: utf-8 -*-
"""
placa_retangular_gauss_seidel.py

Condução de calor em regime permanente em uma placa retangular de 2 m x 1 m (equação de
Laplace), resolvida por Gauss-Seidel direto na malha, sem montar a matriz do sistema.
Contornos: esquerda a 100 °C, topo a 50 °C, base e direita a 0 °C.

Para h = 0,25; 0,125 e 0,0625 m o programa mostra iterações, erro final, resíduo máximo e a
temperatura no ponto (x = 1,0 m; y = 0,5 m), comparada com a solução analítica em série de
Fourier, e grava a malha em outputs/temperaturas_h<h>.txt (pasta ao lado deste arquivo).
"""

import math
import os
import numpy as np

# Pasta de saídas, ao lado deste arquivo (funciona de qualquer diretório)
pasta_saidas = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")

ponto_x, ponto_y = 1.0, 0.5   # ponto de conferência (x, y) [m]
termos_da_serie = 101         # termos ímpares da série de Fourier usados na solução analítica


# ---------------------------------------------------------------------------
# 1. Malha e condições de contorno
# ---------------------------------------------------------------------------
def criar_placa(h, Lx=2.0, Ly=1.0, T_superior=50.0, T_inferior=0.0, T_esquerda=100.0, T_direita=0.0, T_inicial=0.0):
    """Malha (ny + 2) x (nx + 2): linha i = posição y = i*h, coluna j = posição x = j*h.

    As bordas recebem as temperaturas de contorno e os nós internos o chute T_inicial.
    """
    nx = round(Lx / h) - 1   # nós internos em x
    ny = round(Ly / h) - 1   # nós internos em y

    T = np.full((ny + 2, nx + 2), T_inicial)
    T[0, 1:nx + 1]       = T_inferior   # linha de baixo
    T[ny + 1, 1:nx + 1]  = T_superior   # linha de cima
    T[1:ny + 1, 0]       = T_esquerda   # coluna da esquerda
    T[1:ny + 1, nx + 1]  = T_direita    # coluna da direita
    return T


# ---------------------------------------------------------------------------
# 2. Gauss-Seidel sem montar matriz (equação de Laplace)
#    T[i, j] = ( T[i-1, j] + T[i+1, j] + T[i, j-1] + T[i, j+1] ) / 4
# ---------------------------------------------------------------------------
def gauss_seidel_malha_2d(T, tol=1e-6, max_iter=100000):
    """
    Relaxa os nós INTERNOS de T (já com as bordas preenchidas).
    T é modificada no lugar.

    Retorna: iteracoes, erro_final, convergiu
    """
    N_lin, N_col = T.shape

    iteracoes = 0
    erro = np.inf

    # Varre a malha até a maior variação de uma varredura ficar abaixo da tolerância
    while erro > tol and iteracoes < max_iter:
        erro = 0.0

        # Só os nós internos: colunas j
        for j in range(1, N_col - 1):
            # e linhas i
            for i in range(1, N_lin - 1):
                antigo = T[i, j]

                # Média dos quatro vizinhos, já usando os valores atualizados nesta varredura
                T[i, j] = (T[i - 1, j] + T[i + 1, j]
                           + T[i, j - 1] + T[i, j + 1]) / 4.0

                erro = max(erro, abs(T[i, j] - antigo))

        iteracoes += 1

    convergiu = erro <= tol
    return iteracoes, erro, convergiu


# ---------------------------------------------------------------------------
# 3. Conferência adicional: max |r_ij|, r_ij = 4*T_ij - (soma dos 4 vizinhos)
# ---------------------------------------------------------------------------
def residuo_maximo_2d(T):
    """Maior resíduo da equação de diferenças entre os nós internos."""
    N_lin, N_col = T.shape
    max_res = 0.0

    # Percorre só os nós internos (colunas j e linhas i)
    for j in range(1, N_col - 1):
        # linhas i do nó interno
        for i in range(1, N_lin - 1):
            res = abs(4 * T[i, j] - (T[i - 1, j] + T[i + 1, j]
                                     + T[i, j - 1] + T[i, j + 1]))
            # Guarda o maior resíduo encontrado até agora
            if res > max_res:
                max_res = res

    return max_res


# ---------------------------------------------------------------------------
# 4. Solução analítica (série de Fourier, superposição das quatro bordas)
# ---------------------------------------------------------------------------
def razao_senos_hiperbolicos(a, b):
    """sinh(a)/sinh(b) para 0 <= a <= b, sem overflow quando a e b são grandes."""
    return math.exp(a - b) * (1.0 - math.exp(-2.0 * a)) / (1.0 - math.exp(-2.0 * b))


def temperatura_analitica(x, y, Lx=2.0, Ly=1.0, T_superior=50.0, T_inferior=0.0,
                          T_esquerda=100.0, T_direita=0.0):
    """T(x, y) exata: soma das soluções com uma borda aquecida e as outras três a 0 °C."""
    soma = 0.0
    # Só os termos ímpares n = 1, 3, 5, ... contribuem (borda com temperatura uniforme)
    for n in range(1, 2 * termos_da_serie, 2):
        # Bordas verticais (esquerda e direita): senos em y
        k = n * math.pi / Ly
        soma += 4.0 / (n * math.pi) * math.sin(k * y) * (
            T_esquerda * razao_senos_hiperbolicos(k * (Lx - x), k * Lx)
            + T_direita * razao_senos_hiperbolicos(k * x, k * Lx))
        # Bordas horizontais (base e topo): senos em x
        k = n * math.pi / Lx
        soma += 4.0 / (n * math.pi) * math.sin(k * x) * (
            T_inferior * razao_senos_hiperbolicos(k * (Ly - y), k * Ly)
            + T_superior * razao_senos_hiperbolicos(k * y, k * Ly))
    return soma


# ---------------------------------------------------------------------------
# 5. Apresentar os resultados
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    os.makedirs(pasta_saidas, exist_ok=True)
    valores_h = [0.25, 0.125, 0.0625]
    temperatura_exata = temperatura_analitica(ponto_x, ponto_y)

    # Resolve, confere e grava a placa para cada espaçamento de malha
    for h in valores_h:
        T = criar_placa(h)                                        # monta a placa
        iters, erro_final, convergiu = gauss_seidel_malha_2d(T)   # resolve
        max_res = residuo_maximo_2d(T)                            # confere

        print(f"\n--- Resultados para h = {h} ---")
        print(f"Convergiu: {convergiu}")
        print(f"Iterações necessárias: {iters}")
        print(f"Erro final: {erro_final:.2e}")
        print(f"Máximo resíduo |r_ij|: {max_res:.2e}")

        # Nó do ponto (x = 1,0 m; y = 0,5 m): linha i = y/h, coluna j = x/h
        i_p = round(ponto_y / h)
        j_p = round(ponto_x / h)
        print(f"Temperatura em (x=1,0 m; y=0,5 m): {T[i_p, j_p]:.4f} °C "
              f"(analítica: {temperatura_exata:.4f} °C; diferença: {T[i_p, j_p] - temperatura_exata:+.4f} °C)")
        # Item (a): salva a matriz (incluindo as bordas) em arquivo de dados
        np.savetxt(os.path.join(pasta_saidas, f"temperaturas_h{h}.txt"), T, fmt="%.4f")
