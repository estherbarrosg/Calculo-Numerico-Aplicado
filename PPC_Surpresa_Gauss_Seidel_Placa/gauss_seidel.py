"""
gauss_seidel.py

Método iterativo de Gauss-Seidel, em duas formas:

    gauss_seidel_malha_2d(...)   para a equação de Laplace em uma malha 2D, SEM
                                 montar a matriz de coeficientes (cada nó vira a
                                 média dos quatro vizinhos);
    gauss_seidel_sistema(...)    para um sistema linear A*x = b qualquer, com
                                 fator de relaxamento opcional.

A ideia do método: cada incógnita é atualizada com a própria equação e os
valores atualizados são usados IMEDIATAMENTE nas contas seguintes da mesma
varredura. Isso o diferencia do método de Jacobi, que só usa valores da
varredura anterior, e costuma acelerar a convergência.

As funções são genéricas e não dependem do problema da placa.
"""


def gauss_seidel_malha_2d(temperaturas_iniciais, tolerancia, max_iteracoes):
    """
    Gauss-Seidel para a equação de Laplace em uma malha uniforme.

    Atualiza apenas os nós INTERNOS; os nós das bordas são condições de contorno
    (valores fixos conhecidos) e nunca mudam.

    Entradas:
        temperaturas_iniciais : matriz (n+2) x (n+2) com bordas e chute inicial,
                                indexada por [j][i]; não é modificada
        tolerancia            : o método para quando a maior variação de um nó
                                entre duas varreduras é menor que este valor [°C]
        max_iteracoes         : número máximo de varreduras permitido

    Saídas (quatro valores):
        temperaturas : matriz com a solução (uma cópia nova)
        iteracoes    : número de varreduras realizadas
        erro_final   : maior variação de temperatura na última varredura [°C]
        convergiu    : True se erro_final < tolerancia
    """
    temperaturas = [linha[:] for linha in temperaturas_iniciais]
    tamanho = len(temperaturas)

    iteracoes = 0
    erro = float("inf")  # valor "infinito" só para entrar no primeiro laço

    # Varre a malha até a maior variação entre duas varreduras ficar abaixo da tolerância
    while erro > tolerancia and iteracoes < max_iteracoes:
        erro = 0.0
        for j in range(1, tamanho - 1):          # linhas internas
            for i in range(1, tamanho - 1):      # colunas internas
                valor_antigo = temperaturas[j][i]

                # Atualização imediata: média dos quatro vizinhos, usando os
                # valores mais recentes (os vizinhos de baixo e da esquerda já
                # foram atualizados nesta varredura)
                temperaturas[j][i] = (temperaturas[j][i - 1] + temperaturas[j][i + 1]
                                      + temperaturas[j - 1][i] + temperaturas[j + 1][i]) / 4.0

                erro = max(erro, abs(temperaturas[j][i] - valor_antigo))

        iteracoes += 1

    return temperaturas, iteracoes, erro, erro < tolerancia


def residuo_maximo_malha(temperaturas):
    """
    Resíduo máximo das equações discretizadas nos nós internos:

        r[i,j] = 4*T[i,j] - (T[i-1,j] + T[i+1,j] + T[i,j-1] + T[i,j+1])

    Mede o quanto a solução ainda deixa de satisfazer cada equação (zero na
    solução exata do sistema discretizado). É uma conferência diferente do erro
    de parada, que mede a variação entre varreduras.

    Entrada:
        temperaturas : matriz (n+2) x (n+2) indexada por [j][i]

    Saída:
        max |r[i,j]|
    """
    tamanho = len(temperaturas)
    maior_residuo = 0.0
    # Percorre só os nós internos (o contorno tem temperatura fixa)
    for j in range(1, tamanho - 1):
        # Resíduo da equação de diferenças no nó: 4 T(i,j) menos a soma dos quatro vizinhos
        for i in range(1, tamanho - 1):
            residuo = abs(4.0 * temperaturas[j][i]
                          - (temperaturas[j][i - 1] + temperaturas[j][i + 1]
                             + temperaturas[j - 1][i] + temperaturas[j + 1][i]))
            maior_residuo = max(maior_residuo, residuo)
    return maior_residuo


def gauss_seidel_sistema(matriz_A, vetor_b, tolerancia, max_iteracoes, relaxamento):
    """
    Gauss-Seidel para um sistema linear A*x = b, com relaxamento.

    Para cada incógnita i, isola x_i na equação i:

        x_calculado = (b_i - soma_(j != i) A_ij * x_j) / A_ii

    e aplica o fator de relaxamento lambda:

        x_i = lambda * x_calculado + (1 - lambda) * x_i(anterior)

    lambda = 1 é o Gauss-Seidel padrão; lambda > 1 é sobre-relaxamento;
    lambda < 1 é sub-relaxamento. O método converge, por exemplo, se a matriz
    for diagonalmente dominante.

    Entradas:
        matriz_A      : matriz dos coeficientes (lista de listas, n x n)
        vetor_b       : termos independentes (lista de n valores)
        tolerancia    : para quando o maior erro relativo entre varreduras é
                        menor que este valor (fração, não porcentagem)
        max_iteracoes : número máximo de varreduras permitido
        relaxamento   : fator lambda

    Saídas (três valores):
        solucao   : vetor x (None se algum A_ii for zero)
        historico : lista com uma tupla por varredura: (k, x, erro relativo máximo)
        convergiu : True se o critério de parada foi atendido
    """
    n = len(vetor_b)
    solucao = [0.0] * n   # chute inicial: zeros
    historico = []

    # Cada volta é uma varredura completa por todas as incógnitas
    for iteracao in range(1, max_iteracoes + 1):
        solucao_anterior = solucao[:]   # cópia da varredura anterior
        erro_maximo = 0.0

        # Calcula cada incógnita x_i isolando-a na equação i
        for i in range(n):
            # O método falha se o elemento da diagonal for zero
            if matriz_A[i][i] == 0.0:
                return None, historico, False

            soma = vetor_b[i]
            # Soma os termos de todas as outras incógnitas da equação i
            for j in range(n):
                # O termo da diagonal fica de fora: é a incógnita que está sendo isolada
                if j != i:
                    # solucao[j] já contém o valor mais recente disponível
                    soma = soma - matriz_A[i][j] * solucao[j]

            valor_calculado = soma / matriz_A[i][i]
            solucao[i] = relaxamento * valor_calculado + (1.0 - relaxamento) * solucao_anterior[i]

            # Erro relativo desta variável (absoluto se o valor novo for zero)
            variacao = abs(solucao[i] - solucao_anterior[i])
            # Erro relativo quando o valor novo não é zero (senão fica o absoluto)
            if solucao[i] != 0.0:
                variacao = variacao / abs(solucao[i])
            erro_maximo = max(erro_maximo, variacao)

        historico.append((iteracao, solucao[:], erro_maximo))

        # Critério de parada: a maior variação relativa da varredura ficou abaixo da tolerância
        if erro_maximo < tolerancia:
            return solucao, historico, True

    return solucao, historico, False


def residuo_maximo_sistema(matriz_A, solucao, vetor_b):
    """
    Resíduo máximo de uma solução de A*x = b: max |A*x - b|.

    Entradas:
        matriz_A : matriz do sistema
        solucao  : vetor x calculado
        vetor_b  : termos independentes

    Saída:
        maior valor absoluto entre os componentes de A*x - b
    """
    n = len(vetor_b)
    maior_residuo = 0.0
    # Resíduo da equação i: |(A x)_i - b_i|; guarda o maior
    for i in range(n):
        produto = sum(matriz_A[i][j] * solucao[j] for j in range(n))
        maior_residuo = max(maior_residuo, abs(produto - vetor_b[i]))
    return maior_residuo
