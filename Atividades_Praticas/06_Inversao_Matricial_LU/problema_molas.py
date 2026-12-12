"""
problema_molas.py

Definição do problema físico da atividade prática 06 (Inversão Matricial por
Decomposição LU): estrutura linear formada por nós conectados por molas, com as
extremidades ligadas a paredes fixas.

Em equilíbrio estático, F = K*u, em que K é a matriz de rigidez, F o vetor de
forças externas e u o vetor de deslocamentos dos nós. A matriz de flexibilidade
é C = K^-1, tal que u = C*F.

Para uma cadeia de n nós móveis e n+1 molas k0, k1, ..., kn:

    K[i][i]   = k_i + k_(i+1)
    K[i][i+1] = K[i+1][i] = -k_(i+1)

Este arquivo contém SOMENTE o problema (dados e equações), sem nenhum método
numérico.
"""

# ---------------------------------------------------------------------------
# Dados do problema (fornecidos no enunciado)
# ---------------------------------------------------------------------------
# Sistema pequeno, com 2 graus de liberdade (3 molas k0, k1, k2) [N/m]
constantes_molas_2gdl = [1000.0, 500.0, 1000.0]

# Sistema com 5 graus de liberdade (6 molas k0, ..., k5) [N/m]
constantes_molas_5gdl = [1200.0, 800.0, 1500.0, 1000.0, 1800.0, 900.0]

# Carregamento do sistema com 5 graus de liberdade [N]
carregamento = [0.0, 100.0, 0.0, -50.0, 25.0]


def montar_matriz_rigidez(constantes_molas):
    """
    Monta a matriz de rigidez K de uma cadeia de molas.

    Entrada:
        constantes_molas : lista [k0, k1, ..., kn] com as n+1 constantes das
                           molas [N/m]

    Saída:
        matriz K (lista de listas, n x n) [N/m], em que n = len(constantes_molas) - 1
    """
    n = len(constantes_molas) - 1   # número de nós móveis (graus de liberdade)
    matriz_rigidez = [[0.0 for _ in range(n)] for _ in range(n)]

    # Monta a linha i da matriz de rigidez (cada nó está ligado a duas molas)
    for i in range(n):
        # Diagonal: soma das duas molas ligadas ao nó i
        matriz_rigidez[i][i] = constantes_molas[i] + constantes_molas[i + 1]
        # Fora da diagonal: a mola entre os nós i e i+1 (matriz simétrica)
        if i + 1 < n:
            matriz_rigidez[i][i + 1] = -constantes_molas[i + 1]
            matriz_rigidez[i + 1][i] = -constantes_molas[i + 1]

    return matriz_rigidez
