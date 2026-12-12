"""
gradiente_descendente.py

Método do aclive máximo (gradiente descendente) com PASSO ÓTIMO exato, para minimizar a
função objetivo do PPC4 (itens 8 a 10 do enunciado).

Em cada iteração m, com Q a potência atual e g = grad J(Q):

    1. T = solução de A T = Q + C T_inf 1       (Thomas)
    2. r = T - T_d
    3. p = solução de A p = r / DT_ref^2        (Thomas)
    4. g = p + lambda Q / Q_ref^2
    5. se ||g|| < tolerância: parar (convergiu)
    6. z = solução de A z = g                   (Thomas)
    7. alpha = g.g / ( z.z / DT_ref^2 + lambda g.g / Q_ref^2 )
    8. Q <- Q - alpha g

O passo do item 7 é o que minimiza exatamente J(Q - alpha g) em alpha. Isso só vale porque
J é QUADRÁTICA em Q, com Hessiana constante H = A^-2 / DT_ref^2 + (lambda / Q_ref^2) I,
simétrica e definida positiva. Como phi(alpha) = J(Q - alpha g) é uma parábola,
phi'(alpha) = 0 dá alpha = g.g / (g.H g), e g.H g = (A^-1 g).(A^-1 g) / DT_ref^2 + lambda g.g / Q_ref^2,
com z = A^-1 g: a fórmula acima. A matriz A^-1 nunca é formada.

Funções para uso externo:
    gradiente_descendente(sistema, peso_lambda)   roda o método e devolve um dicionário
"""

import math  # isfinite: detecta divergência

from modelo_termico import avaliar, resolver
from operacoes_vetoriais import produto_escalar, norma_euclidiana
from problema_barra import (
    numero_de_volumes, escala_temperatura, escala_potencia, temperatura_desejada,
    tolerancia_gradiente, max_iteracoes,
)


def gradiente_descendente(sistema, peso_lambda):
    """
    Parte de Q = 0 e itera até a norma do gradiente cair abaixo da tolerância (ou até
    o limite de iterações).

    Entradas:
        sistema    : resultado de modelo_termico.preparar_sistema
        peso_lambda: lambda da penalização (adimensional, >= 0)

    Saída (dicionário):
        peso_lambda, potencias (Q*), temperaturas (T para Q*), j_inicial, j_final,
        norma_gradiente (final), iteracoes, convergiu, historico_j,
        historico_norma_gradiente (uma entrada por iteração, a primeira é a iteração 0),
        erro_termico (E_T, erro quadrático médio de temperatura [K]),
        norma_potencias (||Q*||_2 [W])
    """
    # Peso negativo premiaria potências grandes: não faz sentido
    if peso_lambda < 0:
        raise ValueError("O peso lambda não pode ser negativo.")

    potencias = [0.0] * numero_de_volumes
    historico_j = []
    historico_norma_gradiente = []
    convergiu = False
    iteracao = 0

    # Cada volta avalia J e o gradiente e dá um passo na direção de maior descida
    while True:
        temperaturas, j, gradiente = avaliar(sistema, potencias, peso_lambda)
        norma_gradiente = norma_euclidiana(gradiente)
        historico_j.append(j)
        historico_norma_gradiente.append(norma_gradiente)

        # J infinito ou NaN: o método divergiu
        if not math.isfinite(j):
            raise ArithmeticError("O método divergiu: J deixou de ser um número finito.")
        # Critério de parada: gradiente praticamente nulo (ponto de mínimo)
        if norma_gradiente < tolerancia_gradiente:
            convergiu = True
            break
        # Limite de iterações atingido sem convergir
        if iteracao >= max_iteracoes:
            break    # J e o gradiente acima já correspondem ao Q final

        z = resolver(sistema, gradiente)                         # A z = g
        gg = produto_escalar(gradiente, gradiente)
        zz = produto_escalar(z, z)
        passo_otimo = gg / (zz / escala_temperatura ** 2 + peso_lambda * gg / escala_potencia ** 2)
        potencias = [q - passo_otimo * gi for q, gi in zip(potencias, gradiente)]
        iteracao += 1

    erro_termico = math.sqrt(sum((t - td) ** 2 for t, td in zip(temperaturas, temperatura_desejada))
                             / numero_de_volumes)
    return {
        "peso_lambda": peso_lambda,
        "potencias": potencias,
        "temperaturas": temperaturas,
        "j_inicial": historico_j[0],
        "j_final": historico_j[-1],
        "norma_gradiente": norma_gradiente,
        "iteracoes": iteracao,
        "convergiu": convergiu,
        "historico_j": historico_j,
        "historico_norma_gradiente": historico_norma_gradiente,
        "erro_termico": erro_termico,
        "norma_potencias": norma_euclidiana(potencias),
    }
