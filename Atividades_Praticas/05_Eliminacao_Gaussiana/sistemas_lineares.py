"""
sistemas_lineares.py

Eliminação gaussiana para sistemas lineares A*x = b: versão ingênua (sem troca
de linhas) e versão com pivoteamento parcial, mais funções auxiliares de
álgebra linear (produto matriz-vetor, resíduo, normas, número de condição).

As duas versões da eliminação seguem exatamente o mesmo procedimento. A única
diferença é a escolha do pivô: no pivoteamento parcial, antes de eliminar cada
coluna, escolhe-se a linha com o maior elemento em valor absoluto e troca-se
essa linha com a linha pivô. Por isso o procedimento está escrito uma só vez
(eliminacao_gaussiana), com um parâmetro que liga ou desliga o pivoteamento
(princípio DRY do Manual de Boas Práticas).

As funções são genéricas: servem para qualquer matriz densa n x n. Nenhuma
delas usa resolvedores prontos de sistemas lineares.

Funções para uso externo:
    eliminacao_ingenua(...)                 eliminação sem pivoteamento
    eliminacao_pivoteamento_parcial(...)    eliminação com pivoteamento parcial
    produto_matriz_vetor(...), residuo(...), norma_infinito(...),
    norma_infinito_matriz(...), numero_condicao_infinito_2x2(...),
    formatar_sistema(...)
"""

import math


def maior_valor_absoluto(matriz):
    """
    Maior elemento da matriz em valor absoluto (usado como escala da matriz).

    Entrada:
        matriz : lista de listas

    Saída:
        maior |A_ij|
    """
    maior = 0.0
    # Percorre todas as linhas da matriz
    for linha in matriz:
        # e todos os elementos de cada linha
        for valor in linha:
            # Guarda o maior valor absoluto encontrado até agora
            if abs(valor) > maior:
                maior = abs(valor)
    return maior


def arredondar(valor, algarismos_significativos):
    """
    Arredonda um número para uma quantidade de algarismos significativos.
    Serve para simular uma aritmética de precisão reduzida.

    Entradas:
        valor                     : número a arredondar
        algarismos_significativos : quantidade de algarismos, ou None para não
                                    arredondar (precisão normal da máquina)

    Saída:
        valor arredondado
    """
    # Sem arredondamento pedido (precisão total) ou valor zero (log10 indefinido): devolve o valor original
    if algarismos_significativos is None or valor == 0.0:
        return valor
    casas_decimais = algarismos_significativos - 1 - math.floor(math.log10(abs(valor)))
    return round(valor, casas_decimais)


def eliminacao_gaussiana(matriz_A, vetor_b, usar_pivoteamento, tolerancia_pivo,
                         algarismos_significativos=None):
    """
    Resolve A*x = b por eliminação gaussiana com substituição retroativa,
    contando as operações de ponto flutuante (FLOPs).

    Eliminação progressiva: para cada coluna k, zera os elementos abaixo da
    diagonal com a operação entre linhas  L_i <- L_i - m_ik * L_k,
    em que o multiplicador é m_ik = A_ik / A_kk. A operação vale também para b.
    Substituição retroativa: calcula x de baixo para cima.

    As entradas NÃO são modificadas (o método trabalha em cópias).

    Entradas:
        matriz_A                  : matriz dos coeficientes (lista de listas, n x n)
        vetor_b                   : vetor do lado direito (lista de n valores)
        usar_pivoteamento         : True para pivoteamento parcial, False para
                                    eliminação ingênua
        tolerancia_pivo           : um pivô é considerado nulo se
                                    |pivô| <= tolerancia_pivo * (maior |A_ij|).
                                    O critério é relativo, para valer em
                                    qualquer escala ou unidade da matriz
        algarismos_significativos : se não for None, arredonda o resultado de
                                    cada operação para essa quantidade de
                                    algarismos (precisão reduzida)

    Saídas (quatro valores):
        solucao          : vetor x (None se um pivô nulo foi detectado)
        etapas           : lista com uma tupla por coluna eliminada:
                           (k, p, pivô, matriz, vetor_b), com k e p contados a
                           partir de 1; p é a linha escolhida como pivô e
                           matriz e vetor_b são os valores APÓS a eliminação
        contagem_mult_div: número de multiplicações e divisões
        contagem_soma_sub: número de somas e subtrações
    """
    n = len(vetor_b)
    A = [linha[:] for linha in matriz_A]   # cópia: a matriz original fica intacta
    b = vetor_b[:]
    limite_pivo = tolerancia_pivo * maior_valor_absoluto(A)

    etapas = []
    contagem_mult_div = 0
    contagem_soma_sub = 0

    # ------------------------------------------------------------------
    # Eliminação progressiva
    # ------------------------------------------------------------------
    for k in range(n - 1):
        # Linha pivô: a própria linha k (ingênua) ou, no pivoteamento parcial,
        # a linha de maior |A_ik| entre k e n-1. A busca é feita uma vez por
        # coluna, fora do laço das linhas eliminadas.
        linha_pivo = k
        # No pivoteamento parcial, procura a linha de maior |A[i][k]| abaixo da diagonal
        if usar_pivoteamento:
            # Percorre as linhas abaixo da linha k
            for i in range(k + 1, n):
                # Elemento maior em módulo: essa linha passa a ser a candidata a pivô
                if abs(A[i][k]) > abs(A[linha_pivo][k]):
                    linha_pivo = i

        # Pivô nulo (ou desprezível na escala da matriz): sistema não pode
        # ser resolvido por esta eliminação
        if abs(A[linha_pivo][k]) <= limite_pivo:
            return None, etapas, contagem_mult_div, contagem_soma_sub

        # Troca de linhas em A e em b (não altera o sistema, só a ordem das equações)
        if linha_pivo != k:
            A[k], A[linha_pivo] = A[linha_pivo], A[k]
            b[k], b[linha_pivo] = b[linha_pivo], b[k]

        # Zera a coluna k abaixo do pivô
        for i in range(k + 1, n):
            multiplicador = arredondar(A[i][k] / A[k][k], algarismos_significativos)
            contagem_mult_div += 1  # divisão

            # Atualiza o restante da linha i: A[i][j] <- A[i][j] - m * A[k][j], com arredondamento
            for j in range(k + 1, n):
                produto = arredondar(multiplicador * A[k][j], algarismos_significativos)
                A[i][j] = arredondar(A[i][j] - produto, algarismos_significativos)
                contagem_mult_div += 1  # multiplicação
                contagem_soma_sub += 1  # subtração

            # A mesma operação é aplicada ao vetor b
            produto_b = arredondar(multiplicador * b[k], algarismos_significativos)
            b[i] = arredondar(b[i] - produto_b, algarismos_significativos)
            contagem_mult_div += 1  # multiplicação
            contagem_soma_sub += 1  # subtração

            A[i][k] = 0.0  # o elemento eliminado vale zero por construção

        # Guarda o estado após a coluna k (k e p contados a partir de 1)
        etapas.append((k + 1, linha_pivo + 1, A[k][k],
                       [linha[:] for linha in A], b[:]))

    # O último pivô, A[n-1][n-1], também não pode ser nulo
    if abs(A[n - 1][n - 1]) <= limite_pivo:
        return None, etapas, contagem_mult_div, contagem_soma_sub

    # ------------------------------------------------------------------
    # Substituição retroativa (de baixo para cima)
    # ------------------------------------------------------------------
    solucao = [0.0] * n
    solucao[n - 1] = arredondar(b[n - 1] / A[n - 1][n - 1], algarismos_significativos)
    contagem_mult_div += 1  # divisão

    # Da penúltima linha até a primeira, cada incógnita usa as que já foram calculadas abaixo
    for i in range(n - 2, -1, -1):
        soma = b[i]
        # Subtrai os termos das incógnitas já conhecidas (à direita da diagonal)
        for j in range(i + 1, n):
            produto = arredondar(A[i][j] * solucao[j], algarismos_significativos)
            soma = arredondar(soma - produto, algarismos_significativos)
            contagem_mult_div += 1  # multiplicação
            contagem_soma_sub += 1  # subtração
        solucao[i] = arredondar(soma / A[i][i], algarismos_significativos)
        contagem_mult_div += 1  # divisão

    return solucao, etapas, contagem_mult_div, contagem_soma_sub


def eliminacao_ingenua(matriz_A, vetor_b, tolerancia_pivo, algarismos_significativos=None):
    """
    Eliminação gaussiana ingênua: nunca troca linhas. Falha se aparecer um pivô nulo.

    Parâmetros e saídas: iguais aos de eliminacao_gaussiana(), sem o parâmetro
    usar_pivoteamento.
    """
    return eliminacao_gaussiana(matriz_A, vetor_b, False, tolerancia_pivo,
                                algarismos_significativos)


def eliminacao_pivoteamento_parcial(matriz_A, vetor_b, tolerancia_pivo,
                                    algarismos_significativos=None):
    """
    Eliminação gaussiana com pivoteamento parcial: antes de eliminar cada
    coluna, escolhe como pivô o maior elemento em valor absoluto da coluna
    (da diagonal para baixo) e troca as linhas.

    Parâmetros e saídas: iguais aos de eliminacao_gaussiana(), sem o parâmetro
    usar_pivoteamento.
    """
    return eliminacao_gaussiana(matriz_A, vetor_b, True, tolerancia_pivo,
                                algarismos_significativos)


def produto_matriz_vetor(matriz, vetor):
    """
    Produto matriz-vetor: y_i = soma_j A_ij * x_j

    Entradas:
        matriz : lista de listas (n x n)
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


def residuo(matriz, solucao, vetor_b):
    """
    Resíduo de uma solução: r = A*x - b. Se x é a solução, r é próximo de zero.

    Entradas:
        matriz  : matriz ORIGINAL do sistema
        solucao : vetor x calculado
        vetor_b : vetor b ORIGINAL

    Saída:
        lista com o vetor resíduo r
    """
    produto = produto_matriz_vetor(matriz, solucao)
    return [produto[i] - vetor_b[i] for i in range(len(vetor_b))]


def norma_infinito(vetor):
    """
    Norma infinito de um vetor: maior valor absoluto entre os componentes.

    Entrada:
        vetor : lista de valores

    Saída:
        max |v_i|
    """
    return max(abs(valor) for valor in vetor)


def norma_infinito_matriz(matriz):
    """
    Norma infinito de uma matriz: maior soma dos valores absolutos de uma linha.

    Entrada:
        matriz : lista de listas

    Saída:
        max_i soma_j |A_ij|
    """
    return max(sum(abs(valor) for valor in linha) for linha in matriz)


def numero_condicao_infinito_2x2(matriz):
    """
    Número de condição de uma matriz 2x2 na norma infinito:
    cond(A) = ||A|| * ||A^-1||.

    A inversa de uma 2x2 tem forma fechada:
        A^-1 = 1/det * [[d, -b], [-c, a]]

    Mede a sensibilidade da solução a pequenas variações em b, e (diferente do
    determinante) não depende das unidades ou da escala das equações.

    Entrada:
        matriz : lista de listas 2x2

    Saída:
        número de condição (infinito se a matriz for singular)
    """
    a, b = matriz[0]
    c, d = matriz[1]
    determinante = a * d - b * c
    # Determinante nulo: a matriz não tem inversa e o número de condição é infinito
    if determinante == 0:
        return math.inf
    inversa = [[d / determinante, -b / determinante],
               [-c / determinante, a / determinante]]
    return norma_infinito_matriz(matriz) * norma_infinito_matriz(inversa)


def formatar_sistema(matriz, vetor_b):
    """
    Converte o sistema [A | b] em linhas de texto, uma por equação.

    Entradas:
        matriz  : lista de listas
        vetor_b : lista de valores

    Saída:
        lista de strings
    """
    linhas = []
    # Uma linha de texto por equação: coeficientes de A e, depois da barra, o termo de b
    for linha, valor_b in zip(matriz, vetor_b):
        elementos = " ".join(f"{valor:10.4f}" for valor in linha)
        linhas.append(f"[{elementos} | {valor_b:10.4f}]")
    return linhas
