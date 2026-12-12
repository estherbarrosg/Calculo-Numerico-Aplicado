"""
metodo_bairstow.py

Método de Bairstow para as raízes (reais e complexas) de um polinômio de grau
arbitrário com coeficientes reais.

Ideia: dividir P(x) pelo fator quadrático x^2 - r x - s. O resto dessa divisão é
um polinômio de grau 1, b0 + b1 (x - r). O par (r, s) é ajustado pelo método de
Newton para zerar b0 e b1. Quando isso acontece, x^2 - r x - s é um fator exato
de P, e suas duas raízes saem da fórmula quadrática. O quociente (grau n - 2)
substitui P, e o processo se repete (deflação) até sobrar um polinômio de grau
1 ou 2, resolvido diretamente.

Convenção de índices: os coeficientes entram em ordem DECRESCENTE,
coeficientes[k] = a_(n-k). Os vetores b e c do código seguem a mesma ordem:

    b[k] = b_(n-k) do enunciado,   c[k] = c_(n-k) do enunciado.

Assim, o resto da divisão é (b_0, b_1) = (b[n], b[n-1]), e as derivadas parciais
são (c_1, c_2, c_3) = (c[n-1], c[n-2], c[n-3]).

A função é genérica: serve para qualquer polinômio. Nada aqui depende do
problema físico.

Funções para uso externo:
    encontrar_fator_quadratico(...)  um fator x^2 - r x - s a partir de (r0, s0)
    bairstow(...)                    todas as raízes, com deflação
    raizes_do_fator(...)             raízes de x^2 - r x - s
"""

import cmath  # raiz quadrada que aceita números negativos (resultado complexo)
import math   # isfinite: detecta divergência (overflow/NaN)


def divisao_sintetica_quadratica(coeficientes, r, s):
    """
    Divide o polinômio por x^2 - r x - s e calcula as derivadas parciais do resto.

    Recorrências (enunciado, eqs. 13 e 16), com k = n - i:
        b[0] = a_n;  b[1] = a_(n-1) + r b[0];  b[k] = a_(n-k) + r b[k-1] + s b[k-2]
        c[0] = b[0]; c[1] = b[1] + r c[0];     c[k] = b[k] + r c[k-1] + s c[k-2]

    Entradas:
        coeficientes : polinômio, ordem decrescente de grau (grau n >= 3)
        r, s         : fator quadrático x^2 - r x - s

    Saídas:
        b : n + 1 valores; b[0..n-2] são os coeficientes do quociente (grau n-2)
            e b[n-1], b[n] são o resto (b_1 e b_0 do enunciado)
        c : n valores, com as derivadas parciais do resto em c[n-1], c[n-2], c[n-3]
    """
    grau = len(coeficientes) - 1
    b = [0.0] * (grau + 1)
    c = [0.0] * grau
    b[0] = coeficientes[0]
    b[1] = coeficientes[1] + r * b[0]
    # Primeira divisão sintética: os b_k (quociente e resto da divisão por x^2 - r x - s)
    for k in range(2, grau + 1):
        b[k] = coeficientes[k] + r * b[k - 1] + s * b[k - 2]
    c[0] = b[0]
    c[1] = b[1] + r * c[0]
    # Segunda divisão sintética: os c_k, que dão as derivadas parciais usadas no Newton
    for k in range(2, grau):
        c[k] = b[k] + r * c[k - 1] + s * c[k - 2]
    return b, c


def raizes_do_fator(r, s):
    """Raízes de x^2 - r x - s pela fórmula quadrática (enunciado, eq. 19), como complexos."""
    raiz_do_discriminante = cmath.sqrt(r * r + 4.0 * s)
    return [(r + raiz_do_discriminante) / 2.0, (r - raiz_do_discriminante) / 2.0]


def encontrar_fator_quadratico(coeficientes, r0, s0, tolerancia, max_iteracoes):
    """
    Newton em (r, s) para anular o resto da divisão por x^2 - r x - s.

    A cada iteração resolve-se, pela regra de Cramer, o sistema (eq. 15)
        c1 dr + c2 ds = -b0
        c2 dr + c3 ds = -b1
    e atualiza-se r <- r + dr, s <- s + ds.

    Critério de parada (misto): |dr| <= tolerancia * max(1, |r|) e o mesmo para s.
    O erro relativo puro, |dr/r|, não serve quando r (ou s) se aproxima de zero,
    o que acontece em polinômios com raízes simétricas (x e -x dão r = 0).

    Entradas:
        coeficientes  : polinômio, ordem decrescente de grau (grau n >= 3)
        r0, s0        : aproximação inicial
        tolerancia    : tolerância do critério de parada
        max_iteracoes : limite de iterações

    Saídas (tupla):
        r, s          : melhor par encontrado
        quociente     : coeficientes de P / (x^2 - r x - s), grau n - 2 (só se convergiu)
        iteracoes     : número de iterações feitas
        convergiu     : True se o critério de parada foi atendido
        historico     : lista com (iteração, r, s, dr, ds) de cada iteração
    """
    grau = len(coeficientes) - 1
    r, s = r0, s0
    historico = []
    # Cada volta corrige (r, s) por Newton até o resto (b1, b0) se anular
    for iteracao in range(1, max_iteracoes + 1):
        b, c = divisao_sintetica_quadratica(coeficientes, r, s)
        resto_b0, resto_b1 = b[grau], b[grau - 1]
        derivada_c1, derivada_c2, derivada_c3 = c[grau - 1], c[grau - 2], c[grau - 3]

        determinante = derivada_c1 * derivada_c3 - derivada_c2 ** 2
        # Determinante nulo: o sistema de Newton é singular e não dá para corrigir (r, s)
        if determinante == 0.0:
            return r, s, None, iteracao - 1, False, historico   # sistema singular: Newton não segue

        delta_r = (-resto_b0 * derivada_c3 + resto_b1 * derivada_c2) / determinante
        delta_s = (-derivada_c1 * resto_b1 + derivada_c2 * resto_b0) / determinante
        r += delta_r
        s += delta_s
        historico.append((iteracao, r, s, delta_r, delta_s))

        # r ou s viraram infinito ou NaN: o método divergiu
        if not (math.isfinite(r) and math.isfinite(s)):
            return r, s, None, iteracao, False, historico        # divergiu (overflow)

        # Critério de parada: as correções relativas de r e s ficaram abaixo da tolerância
        if abs(delta_r) <= tolerancia * max(1.0, abs(r)) and abs(delta_s) <= tolerancia * max(1.0, abs(s)):
            b_final, _ = divisao_sintetica_quadratica(coeficientes, r, s)
            return r, s, b_final[:grau - 1], iteracao, True, historico
    return r, s, None, max_iteracoes, False, historico


def bairstow(coeficientes, r0, s0, tolerancia, max_iteracoes):
    """
    Todas as raízes de um polinômio de grau arbitrário (n >= 1) pelo método de Bairstow.

    O primeiro fator é procurado a partir de (r0, s0). Cada fator seguinte parte
    do par (r, s) do fator anterior, sobre o polinômio já deflacionado (prática
    usual: o par anterior costuma ser uma boa aproximação inicial e, em alguns
    casos, o par (r0, s0) original dá sistema singular no polinômio deflacionado,
    como ocorre com (1, 1) no polinômio de 7a ordem do PPC2). Quando sobra grau 2, a
    fórmula quadrática é aplicada direto (r = -a1/a2, s = -a0/a2); quando sobra
    grau 1, a raiz é -a0/a1.

    Saídas (tupla):
        raizes    : lista de complexos (as reais têm parte imaginária nula)
        fatores   : lista de (r, s, iterações) de cada fator quadrático extraído;
                    o fator final de grau 2 vem com 0 iterações
        convergiu : False se algum fator não convergiu (as raízes são só as já obtidas)
    """
    raizes = []
    fatores = []
    polinomio_atual = list(coeficientes)
    r, s = r0, s0

    # Enquanto o grau for 3 ou mais, extrai um fator quadrático e divide o polinômio por ele
    while len(polinomio_atual) - 1 >= 3:
        r, s, quociente, iteracoes, convergiu, _ = encontrar_fator_quadratico(
            polinomio_atual, r, s, tolerancia, max_iteracoes)
        # Se um fator não converge, devolve só as raízes já obtidas
        if not convergiu:
            return raizes, fatores, False
        raizes += raizes_do_fator(r, s)
        fatores.append((r, s, iteracoes))
        polinomio_atual = quociente

    grau_restante = len(polinomio_atual) - 1
    # Sobrou grau 2: o próprio quociente é o último fator quadrático
    if grau_restante == 2:
        r = -polinomio_atual[1] / polinomio_atual[0]
        s = -polinomio_atual[2] / polinomio_atual[0]
        raizes += raizes_do_fator(r, s)
        fatores.append((r, s, 0))
    # Sobrou grau 1: a última raiz é real e sai direto da equação linear
    elif grau_restante == 1:
        raizes.append(complex(-polinomio_atual[1] / polinomio_atual[0], 0.0))
    return raizes, fatores, True
