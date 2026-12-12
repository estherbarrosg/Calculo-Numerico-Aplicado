# -*- coding: utf-8 -*-
"""
metodos_numericos.py

Métodos numéricos genéricos usados no problema da bomba centrífuga. Nenhuma função
deste módulo conhece o problema físico: todas recebem a função (ou o sistema) como
argumento e devolvem o resultado e o histórico, e quem imprime é o main.py.

Funções para uso externo:
    eliminacao_gauss_pivoteamento(matriz, vetor, limite_pivo)    sistema linear Ax = b
    residuo_sistema(matriz, vetor, solucao)                     r = Ax - b
    razao_aurea_maximo(funcao, a, b, tolerancia, max_iteracoes)  máximo em [a, b]
    falsa_posicao(funcao, a, b, tolerancia, max_iteracoes)       raiz em [a, b]
    bairstow(coeficientes, r, s, tolerancia, max_iteracoes)      todas as raízes de um polinômio
    newton_raphson(funcao, derivada, chute, tolerancia, max_iteracoes)
    secante(funcao, chute0, chute1, tolerancia, max_iteracoes)
    interpolacao_quadratica(funcao, x1, x2, x3, tolerancia, max_iteracoes)   mínimo
"""

import math    # raiz quadrada (razão áurea)
import cmath   # raiz quadrada que aceita números negativos (raízes complexas no Bairstow)


# ==============================================================================
# SISTEMA LINEAR: ELIMINAÇÃO GAUSSIANA COM PIVOTEAMENTO PARCIAL
# ==============================================================================
def eliminacao_gauss_pivoteamento(matriz, vetor, limite_pivo):
    """Resolve A x = b por eliminação gaussiana com pivoteamento parcial.

    As entradas não são alteradas (a eliminação trabalha em cópias).
    Devolve (solucao, etapas), em que cada etapa é (k, linha_pivo, pivo), contadas a
    partir de 1. Levanta ArithmeticError se aparecer um pivô nulo (sistema singular).
    """
    A = [linha[:] for linha in matriz]   # cópias: a eliminação ESTRAGA A e b
    b = vetor[:]
    n = len(b)
    etapas = []

    # --- Fase 1: eliminação progressiva ---------------------------------------
    # k = coluna que vamos zerar abaixo da diagonal
    for k in range(n - 1):

        # Procura, da linha k para baixo, a linha com maior valor absoluto na coluna k
        max_index = k
        maior_valor = abs(A[k][k])
        # Percorre as linhas abaixo da linha k
        for i in range(k + 1, n):
            # Achou um valor maior em módulo: essa linha passa a ser a candidata a pivô
            if abs(A[i][k]) > maior_valor:
                maior_valor = abs(A[i][k])
                max_index = i

        # Se até o MAIOR valor da coluna é (quase) zero, não tem como continuar
        if maior_valor <= limite_pivo:
            raise ArithmeticError(f"ERRO: pivô nulo na etapa k = {k + 1}. "
                                  "Sistema singular, programa encerrado.")

        # Troca de linhas (em A e em b) para o maior valor ficar na diagonal
        if max_index != k:
            A[k], A[max_index] = A[max_index], A[k]
            b[k], b[max_index] = b[max_index], b[k]

        # Guarda a etapa (+1 porque o Python conta a partir de 0)
        etapas.append((k + 1, max_index + 1, A[k][k]))

        # Zera a coluna k em cada linha abaixo do pivô
        for i in range(k + 1, n):
            m = A[i][k] / A[k][k]            # multiplicador
            # Linha i <- linha i - m * linha k
            for j in range(k, n):
                A[i][j] -= m * A[k][j]
            b[i] -= m * b[k]

    # O último pivô (A[n-1][n-1]) também precisa ser diferente de zero
    if abs(A[n - 1][n - 1]) <= limite_pivo:
        raise ArithmeticError("ERRO: último pivô nulo. Sistema singular, programa encerrado.")

    # --- Fase 2: substituição regressiva (de baixo para cima) -----------------
    x = [0.0] * n
    x[n - 1] = b[n - 1] / A[n - 1][n - 1]
    # Da penúltima linha até a primeira, cada incógnita usa as já calculadas abaixo
    for i in range(n - 2, -1, -1):
        soma = b[i]
        # Subtrai os termos das incógnitas já conhecidas (à direita da diagonal)
        for j in range(i + 1, n):
            soma -= A[i][j] * x[j]
        x[i] = soma / A[i][i]
    return x, etapas


def residuo_sistema(matriz, vetor, solucao):
    """Resíduo r = A x - b, calculado com a matriz e o vetor ORIGINAIS."""
    n = len(vetor)
    residuo = []
    # Uma componente do resíduo por equação
    for i in range(n):
        soma = 0.0
        # Produto da linha i de A pelo vetor solução
        for j in range(n):
            soma += matriz[i][j] * solucao[j]
        residuo.append(soma - vetor[i])
    return residuo


# ==============================================================================
# OTIMIZAÇÃO 1D: RAZÃO ÁUREA (MÁXIMO)
# ==============================================================================
def razao_aurea_maximo(funcao, a, b, tolerancia=1e-6, max_iteracoes=200):
    """Máximo de uma função unimodal em [a, b] pela razão áurea.

    Devolve (ponto, valor, iteracoes, avaliacoes). Por convenção, as avaliações incluem
    a avaliação final no ponto médio do último intervalo.
    """
    phi = (math.sqrt(5.0) - 1.0) / 2.0   # razão áurea (0,618...)
    x1 = b - phi * (b - a)               # ponto interno da esquerda
    x2 = a + phi * (b - a)               # ponto interno da direita
    f1 = funcao(x1)
    f2 = funcao(x2)

    iteracoes = 0
    avaliacoes = 2                       # já fizemos duas avaliações acima

    # Cada volta descarta a parte do intervalo que não contém o máximo
    while (b - a) > tolerancia and iteracoes < max_iteracoes:
        iteracoes += 1
        # O máximo está à esquerda de x2: descarta o lado direito
        if f1 > f2:
            b = x2
            x2 = x1
            f2 = f1                      # reaproveita a avaliação (não recalcula)
            x1 = b - phi * (b - a)
            f1 = funcao(x1)              # só 1 avaliação nova
        # O máximo está à direita de x1: descarta o lado esquerdo
        else:
            a = x1
            x1 = x2
            f1 = f2                      # reaproveita a avaliação
            x2 = a + phi * (b - a)
            f2 = funcao(x2)              # só 1 avaliação nova
        avaliacoes += 1

    ponto = (a + b) / 2.0
    valor = funcao(ponto)
    avaliacoes += 1                      # conta também a avaliação final
    return ponto, valor, iteracoes, avaliacoes


# ==============================================================================
# RAÍZES: FALSA POSIÇÃO, BAIRSTOW, NEWTON-RAPHSON E SECANTE
# ==============================================================================
def falsa_posicao(funcao, a, b, tolerancia=1e-6, max_iteracoes=50):
    """Raiz de f em [a, b] pela falsa posição.

    Devolve (raiz, iteracoes, historico, convergiu); cada linha do histórico é
    (k, a, b, raiz_k, f(raiz_k)). Sem mudança de sinal em [a, b], devolve
    (None, 0, [], False).
    """
    historico = []
    # f(a) e f(b) precisam ter sinais opostos para haver raiz garantida
    if funcao(a) * funcao(b) > 0:
        return None, 0, historico, False

    # Cada volta troca f pela reta que liga (a, f(a)) a (b, f(b)) e usa a raiz dela
    for k in range(1, max_iteracoes + 1):
        fa = funcao(a)
        fb = funcao(b)
        raiz = (a * fb - b * fa) / (fb - fa)   # fórmula da falsa posição
        f_raiz = funcao(raiz)
        historico.append((k, a, b, raiz, f_raiz))
        # Critério de parada: |f(raiz)| abaixo da tolerância
        if abs(f_raiz) < tolerancia:
            return raiz, k, historico, True
        # Mantém o extremo que continua com sinal oposto ao de f(raiz)
        if fa * f_raiz < 0:
            b = raiz
        else:
            a = raiz
    return raiz, max_iteracoes, historico, False


def bairstow(coeficientes, r, s, tolerancia=1e-10, max_iteracoes=100):
    """Todas as raízes do polinômio a[0] + a[1] x + ... + a[n] x^n.

    coeficientes começa pelo TERMO INDEPENDENTE; (r, s) são os valores iniciais do
    fator quadrático x² - r x - s. Devolve (raizes, total_de_iteracoes).
    Levanta ArithmeticError se o método falhar.
    """
    a = coeficientes[:]          # cópia, para não alterar a lista original
    raizes = []
    n = len(a) - 1               # grau do polinômio
    total_iteracoes = 0

    # Enquanto sobrar grau 3 ou mais, extrai um fator quadrático e divide o polinômio
    while n >= 3:
        ri = r
        si = s
        convergiu = False
        # Cada volta corrige (ri, si) por Newton até o resto (b0, b1) se anular
        for _ in range(max_iteracoes):
            total_iteracoes += 1
            b = [0.0] * (n + 1)
            c = [0.0] * (n + 1)
            # Divisão sintética pelo fator quadrático (recorrência dos b)
            b[n] = a[n]
            b[n - 1] = a[n - 1] + ri * b[n]
            # Do grau n-2 até o termo independente
            for i in range(n - 2, -1, -1):
                b[i] = a[i] + ri * b[i + 1] + si * b[i + 2]
            # Derivadas parciais (recorrência dos c)
            c[n] = b[n]
            c[n - 1] = b[n - 1] + ri * c[n]
            # Só até c[1]: o sistema de Newton usa c1, c2 e c3
            for i in range(n - 2, 0, -1):
                c[i] = b[i] + ri * c[i + 1] + si * c[i + 2]
            # Sistema 2x2 resolvido pela regra de Cramer:
            #   c1*dr + c2*ds = -b0
            #   c2*dr + c3*ds = -b1
            det = c[1] * c[3] - c[2] * c[2]
            # Determinante nulo: o sistema de Newton é singular
            if det == 0.0:
                raise ArithmeticError("Bairstow: determinante nulo. Tente outros r e s iniciais.")
            dr = (-b[0] * c[3] + b[1] * c[2]) / det
            ds = (-b[1] * c[1] + b[0] * c[2]) / det
            ri = ri + dr
            si = si + ds
            # Critério de parada: as correções de r e s ficaram abaixo da tolerância
            if abs(dr) < tolerancia and abs(ds) < tolerancia:
                convergiu = True
                break
        # Sem convergência não dá para seguir com a divisão do polinômio
        if not convergiu:
            raise ArithmeticError("Bairstow não convergiu. Tente outros r e s iniciais.")
        # Raízes do fator quadrático x² - ri x - si = 0 (cmath aceita raiz de negativo)
        d = cmath.sqrt(ri * ri + 4.0 * si)
        raizes.append((ri + d) / 2.0)
        raizes.append((ri - d) / 2.0)
        # O que sobrou da divisão (b2, b3, ..., bn) é o novo polinômio, de grau n - 2
        a = b[2:]
        n = n - 2

    # Sobrou grau 2: o próprio quociente é um fator quadrático, resolvido por Bhaskara
    if n == 2:
        d = cmath.sqrt(a[1] ** 2 - 4.0 * a[2] * a[0])
        raizes.append((-a[1] + d) / (2.0 * a[2]))
        raizes.append((-a[1] - d) / (2.0 * a[2]))
    # Sobrou grau 1: a última raiz é real e sai direto da equação linear
    elif n == 1:
        raizes.append(complex(-a[0] / a[1], 0.0))
    return raizes, total_iteracoes


def newton_raphson(funcao, derivada, chute, tolerancia=1e-8, max_iteracoes=100):
    """Raiz de f pelo método de Newton-Raphson (f e f' são passadas como argumento).

    Devolve (raiz, iteracoes, historico, convergiu); cada linha do histórico é
    (k, x_k, f(x_k), |x_k - x_(k-1)|).
    """
    x = chute
    historico = []
    # Cada volta segue a reta tangente até ela cruzar o eixo x
    for k in range(1, max_iteracoes + 1):
        x_novo = x - funcao(x) / derivada(x)
        erro = abs(x_novo - x)
        historico.append((k, x_novo, funcao(x_novo), erro))
        x = x_novo
        # Critério de parada: a correção ficou abaixo da tolerância
        if erro < tolerancia:
            return x, k, historico, True
    return x, max_iteracoes, historico, False


def secante(funcao, chute0, chute1, tolerancia=1e-8, max_iteracoes=100):
    """Raiz de f pelo método da secante (usa só f, sem derivada).

    Devolve (raiz, iteracoes, historico, convergiu), com o histórico no mesmo formato
    do newton_raphson.
    """
    historico = []
    # Cada volta troca a derivada pela inclinação da reta entre os dois últimos pontos
    for k in range(1, max_iteracoes + 1):
        f0 = funcao(chute0)
        f1 = funcao(chute1)
        x_novo = chute1 - f1 * (chute1 - chute0) / (f1 - f0)
        erro = abs(x_novo - chute1)
        historico.append((k, x_novo, funcao(x_novo), erro))
        chute0 = chute1
        chute1 = x_novo
        # Critério de parada: a correção ficou abaixo da tolerância
        if erro < tolerancia:
            return x_novo, k, historico, True
    return chute1, max_iteracoes, historico, False


# ==============================================================================
# OTIMIZAÇÃO 1D: INTERPOLAÇÃO QUADRÁTICA (MÍNIMO)
# ==============================================================================
def interpolacao_quadratica(funcao, x1, x2, x3, tolerancia=1e-6, max_iteracoes=200):
    """Mínimo de f pela interpolação quadrática, a partir da tripla x1 < x2 < x3.

    Devolve (x_min, f_min, iteracoes, avaliacoes, protecoes), em que protecoes conta
    os passos de razão áurea usados quando o vértice da parábola não serve.
    Levanta ValueError se a tripla inicial não "prender" um mínimo.
    """
    f1 = funcao(x1)
    f2 = funcao(x2)
    f3 = funcao(x3)
    avaliacoes = 3

    # Verificação da tripla: o ponto do meio precisa ter o MENOR valor de f
    if not (f2 < f1 and f2 < f3):
        raise ValueError(f"ERRO: tripla inicial inválida: f({x1}) = {f1:.6f}, "
                         f"f({x2}) = {f2:.6f}, f({x3}) = {f3:.6f}")

    tau = (math.sqrt(5.0) - 1.0) / 2.0
    iteracoes = 0
    protecoes = 0              # quantas vezes foi preciso usar o passo de razão áurea
    x_novo_anterior = None     # guarda o vértice da iteração anterior

    # Para quando o intervalo ficar menor que a tolerância (critério principal)
    while (x3 - x1) > tolerancia and iteracoes < max_iteracoes:

        # Parábola por diferenças divididas: p(x) = A x² + B x + D
        d1 = (f2 - f1) / (x2 - x1)
        a_parabola = ((f3 - f2) / (x3 - x2) - d1) / (x3 - x1)
        b_parabola = d1 - a_parabola * (x1 + x2)

        # Decide se dá para confiar na parábola
        usar_parabola = True
        # A <= 0 (ou quase zero): a parábola não tem mínimo
        if a_parabola <= 1e-14:
            usar_parabola = False
        else:
            x_novo = -b_parabola / (2.0 * a_parabola)   # vértice da parábola
            perto_de_algum = min(abs(x_novo - x1), abs(x_novo - x2), abs(x_novo - x3)) < 1e-12
            # Vértice fora do intervalo ou colado em um dos pontos: não serve
            if x_novo <= x1 or x_novo >= x3 or perto_de_algum:
                usar_parabola = False

        # Proteção: um passo de razão áurea dentro do maior subintervalo
        if not usar_parabola:
            protecoes += 1
            # O subintervalo da esquerda é o maior: o novo ponto vai para ele
            if (x2 - x1) > (x3 - x2):
                x_novo = x2 - (1.0 - tau) * (x2 - x1)
            else:
                x_novo = x2 + (1.0 - tau) * (x3 - x2)

        f_novo = funcao(x_novo)        # UMA única avaliação nova por iteração
        avaliacoes += 1
        iteracoes += 1

        # Atualiza a tripla, sempre mantendo o menor valor no meio
        # Novo ponto à esquerda do meio
        if x_novo < x2:
            # Mais baixo que o meio: vira o novo meio
            if f_novo < f2:
                x3, f3 = x2, f2             # o antigo meio vira o extremo direito
                x2, f2 = x_novo, f_novo     # o novo ponto vira o meio
            else:
                x1, f1 = x_novo, f_novo     # o novo ponto vira o extremo esquerdo
        # Novo ponto à direita do meio
        else:
            # Mais baixo que o meio: vira o novo meio
            if f_novo < f2:
                x1, f1 = x2, f2             # o antigo meio vira o extremo esquerdo
                x2, f2 = x_novo, f_novo     # o novo ponto vira o meio
            else:
                x3, f3 = x_novo, f_novo     # o novo ponto vira o extremo direito

        # Critério secundário: o vértice quase não mudou entre duas iterações
        if x_novo_anterior is not None and abs(x_novo - x_novo_anterior) < tolerancia:
            break
        x_novo_anterior = x_novo

    return x2, f2, iteracoes, avaliacoes, protecoes
