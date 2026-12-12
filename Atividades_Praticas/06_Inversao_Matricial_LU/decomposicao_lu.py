"""
decomposicao_lu.py

Decomposição LU e inversão matricial por decomposição LU.

A matriz K é fatorada UMA ÚNICA VEZ, K = L*U, em que L é triangular inferior com
diagonal igual a 1 e U é triangular superior. A coluna j da inversa C = K^-1
é a solução de K*c_j = e_j, em que e_j é a coluna j da matriz identidade.
Com a fatoração, isso vira dois sistemas triangulares:

    L*y = e_j    (substituição progressiva)
    U*c_j = y    (substituição regressiva)

Reutilizar L e U para todas as colunas é a vantagem do método: a fatoração custa
cerca de n^3/3 multiplicações, e cada coluna custa só cerca de n^2.

As funções são genéricas: servem para qualquer matriz quadrada que admita
decomposição LU sem troca de linhas. Nenhuma usa rotinas prontas de fatoração ou
inversão.

Funções para uso externo:
    decomposicao_lu(...), substituicao_progressiva(...),
    substituicao_regressiva(...), inversa_por_lu(...),
    produto_matrizes(...), produto_matriz_vetor(...), erro_maximo_entre(...),
    identidade(...)
"""


def identidade(n):
    """
    Matriz identidade n x n.

    Entrada:
        n : dimensão

    Saída:
        lista de listas com 1 na diagonal e 0 fora dela
    """
    return [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]


def decomposicao_lu(matriz, tolerancia_pivo):
    """
    Decomposição LU por eliminação de Gauss (L com diagonal 1).

    Para cada coluna k e cada linha i abaixo, o multiplicador
    fator = U[i][k] / U[k][k] é guardado em L[i][k], e a linha k multiplicada
    por esse fator é subtraída da linha i de U.

    Entradas:
        matriz          : matriz K a fatorar (lista de listas, n x n); não é modificada
        tolerancia_pivo : um pivô é considerado nulo se
                          |pivô| <= tolerancia_pivo * (maior |K_ij|)

    Saída:
        tupla (L, U), ou (None, None) se um pivô nulo for detectado (a matriz
        é singular ou exige troca de linhas)
    """
    n = len(matriz)
    L = identidade(n)                                  # L começa como a identidade
    U = [linha[:] for linha in matriz]                 # U começa como uma cópia de K
    maior_elemento = max(abs(valor) for linha in matriz for valor in linha)
    limite_pivo = tolerancia_pivo * maior_elemento

    # Eliminação de Gauss coluna a coluna: U recebe a matriz triangular e L guarda os multiplicadores
    for k in range(n - 1):
        # Pivô nulo (ou desprezível na escala da matriz): sem troca de linhas, a decomposição falha
        if abs(U[k][k]) <= limite_pivo:
            return None, None

        # Zera a coluna k em cada linha abaixo do pivô
        for i in range(k + 1, n):
            fator = U[i][k] / U[k][k]
            L[i][k] = fator                            # multiplicador guardado em L

            # Atualiza o restante da linha i: U[i][j] <- U[i][j] - fator * U[k][j]
            for j in range(k + 1, n):
                U[i][j] = U[i][j] - fator * U[k][j]

            U[i][k] = 0.0                              # elemento eliminado vale zero

    # O último pivô também não pode ser nulo
    if abs(U[n - 1][n - 1]) <= limite_pivo:
        return None, None

    return L, U


def substituicao_progressiva(L, vetor):
    """
    Resolve L*y = vetor por substituição progressiva (de cima para baixo).

    Entradas:
        L      : matriz triangular inferior (lista de listas)
        vetor  : lado direito (lista)

    Saída:
        lista com o vetor y
    """
    n = len(vetor)
    y = [0.0] * n
    # Substituição progressiva: de cima para baixo, porque L é triangular inferior
    for i in range(n):
        soma = vetor[i]
        # Subtrai os termos das incógnitas já conhecidas (à esquerda da diagonal)
        for j in range(i):
            soma = soma - L[i][j] * y[j]
        y[i] = soma / L[i][i]
    return y


def substituicao_regressiva(U, vetor):
    """
    Resolve U*x = vetor por substituição regressiva (de baixo para cima).

    Entradas:
        U      : matriz triangular superior (lista de listas)
        vetor  : lado direito (lista)

    Saída:
        lista com o vetor x
    """
    n = len(vetor)
    x = [0.0] * n
    x[n - 1] = vetor[n - 1] / U[n - 1][n - 1]
    # Substituição regressiva: de baixo para cima, porque U é triangular superior
    for i in range(n - 2, -1, -1):
        soma = vetor[i]
        # Subtrai os termos das incógnitas já conhecidas (à direita da diagonal)
        for j in range(i + 1, n):
            soma = soma - U[i][j] * x[j]
        x[i] = soma / U[i][i]
    return x


def inversa_por_lu(matriz, tolerancia_pivo):
    """
    Inversa de uma matriz por decomposição LU, calculada coluna a coluna.

    A decomposição é feita uma única vez. Para cada coluna j da identidade,
    resolve L*y = e_j e depois U*c_j = y; o vetor c_j é a coluna j da inversa.

    Entradas:
        matriz          : matriz K (lista de listas, n x n)
        tolerancia_pivo : critério de pivô nulo (ver decomposicao_lu)

    Saída:
        tupla (C, L, U) com a inversa e os fatores, ou (None, None, None) se
        a matriz for singular
    """
    n = len(matriz)
    L, U = decomposicao_lu(matriz, tolerancia_pivo)
    # Decomposição falhou (pivô nulo): não há inversa para devolver
    if L is None:
        return None, None, None

    inversa = [[0.0 for _ in range(n)] for _ in range(n)]

    # Cada coluna da inversa é a solução de A x = e_j, reaproveitando a mesma L e U
    for coluna in range(n):
        # Coluna j da identidade: 1 na posição j e 0 nas demais
        e = [0.0] * n
        e[coluna] = 1.0

        y = substituicao_progressiva(L, e)
        x = substituicao_regressiva(U, y)

        # O vetor x é a coluna j da inversa
        for i in range(n):
            inversa[i][coluna] = x[i]

    return inversa, L, U


def produto_matrizes(A, B):
    """
    Produto de duas matrizes quadradas: M_ij = soma_k A_ik * B_kj

    Entradas:
        A, B : listas de listas n x n

    Saída:
        lista de listas n x n
    """
    n = len(A)
    resultado = [[0.0 for _ in range(n)] for _ in range(n)]
    # Produto matricial: o elemento (i, j) é a linha i de A vezes a coluna j de B
    for i in range(n):
        # percorre as colunas j da linha i
        for j in range(n):
            # soma A[i][k] * B[k][j] ao longo de k
            for k in range(n):
                resultado[i][j] += A[i][k] * B[k][j]
    return resultado


def produto_matriz_vetor(matriz, vetor):
    """
    Produto matriz-vetor: y_i = soma_j A_ij * x_j

    Entradas:
        matriz : lista de listas n x n
        vetor  : lista de n valores

    Saída:
        lista com o vetor resultante
    """
    n = len(vetor)
    resultado = [0.0] * n
    # Para cada linha da matriz,
    for i in range(n):
        # soma os produtos dos elementos da linha pelos elementos do vetor
        for j in range(n):
            resultado[i] += matriz[i][j] * vetor[j]
    return resultado


def erro_maximo_entre(A, B):
    """
    Maior diferença, em valor absoluto, entre os elementos de duas matrizes.

    Entradas:
        A, B : listas de listas de mesma dimensão

    Saída:
        max |A_ij - B_ij|
    """
    return max(abs(A[i][j] - B[i][j]) for i in range(len(A)) for j in range(len(A[0])))
