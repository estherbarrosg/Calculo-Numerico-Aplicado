"""
problema_reatores.py

Definição do problema físico da atividade prática 05a (Eliminação Gaussiana
Ingênua): rede de cinco reatores de mistura perfeitamente agitados, em regime
permanente.

A conservação de massa da espécie química em cada reator dá um sistema linear
A*c = b para as concentrações c1, ..., c5:

    Q01*c01 + Q31*c3          = (Q12 + Q15)*c1
    Q12*c1                    = (Q23 + Q24 + Q25)*c2
    Q03*c03 + Q23*c2          = (Q31 + Q34)*c3
    Q24*c2 + Q34*c3 + Q54*c5  = Q44*c4
    Q15*c1 + Q25*c2           = (Q54 + Q55)*c5

Em Qij, o primeiro índice é a origem da corrente e o segundo, o destino
(índice 0 = corrente externa de alimentação).

Este arquivo contém SOMENTE o problema (dados e equações), sem nenhum método
numérico.
"""

# ---------------------------------------------------------------------------
# Dados do problema (fornecidos no enunciado)
# Vazões em m^3/min e concentrações em mg/m^3
# ---------------------------------------------------------------------------
vazao_01 = 5.0              # Q01: alimentação externa do reator 1 [m^3/min]
concentracao_01 = 10.0      # c01: concentração da alimentação do reator 1 [mg/m^3]
vazao_03 = 8.0              # Q03: alimentação externa do reator 3 [m^3/min]
concentracao_03 = 20.0      # c03: concentração da alimentação do reator 3 [mg/m^3]

vazao_12 = 3.0              # Q12: reator 1 -> reator 2 [m^3/min]
vazao_15 = 3.0              # Q15: reator 1 -> reator 5 [m^3/min]
vazao_23 = 1.0              # Q23: reator 2 -> reator 3 [m^3/min]
vazao_24 = 1.0              # Q24: reator 2 -> reator 4 [m^3/min]
vazao_25 = 1.0              # Q25: reator 2 -> reator 5 [m^3/min]
vazao_31 = 1.0              # Q31: reator 3 -> reator 1 [m^3/min]
vazao_34 = 8.0              # Q34: reator 3 -> reator 4 [m^3/min]
vazao_44 = 11.0             # Q44: saída do reator 4 [m^3/min]
vazao_54 = 2.0              # Q54: reator 5 -> reator 4 [m^3/min]
vazao_55 = 2.0              # Q55: saída do reator 5 [m^3/min]


def montar_sistema_reatores():
    """
    Monta a matriz dos coeficientes A e o vetor do lado direito b a partir das
    vazões. Cada linha de A é o balanço de massa de um reator; cada coluna
    corresponde a uma concentração c_j.

    Saída:
        tupla (matriz_A, vetor_b), com matriz_A como lista de listas 5 x 5 e
        vetor_b como lista de 5 valores
    """
    matriz_A = [
        [vazao_12 + vazao_15, 0.0, -vazao_31, 0.0, 0.0],
        [-vazao_12, vazao_23 + vazao_24 + vazao_25, 0.0, 0.0, 0.0],
        [0.0, -vazao_23, vazao_31 + vazao_34, 0.0, 0.0],
        [0.0, -vazao_24, -vazao_34, vazao_44, -vazao_54],
        [-vazao_15, -vazao_25, 0.0, 0.0, vazao_54 + vazao_55],
    ]
    vetor_b = [vazao_01 * concentracao_01, 0.0, vazao_03 * concentracao_03, 0.0, 0.0]
    return matriz_A, vetor_b


def balanco_global_massa(concentracoes):
    """
    Balanço de massa de toda a planta: a massa que entra pelas alimentações
    externas deve ser igual à que sai pelos reatores 4 e 5.

    Entrada:
        concentracoes : lista [c1, c2, c3, c4, c5] [mg/m^3]

    Saída:
        tupla (massa_entrando, massa_saindo) [mg/min]
    """
    massa_entrando = vazao_01 * concentracao_01 + vazao_03 * concentracao_03
    massa_saindo = vazao_44 * concentracoes[3] + vazao_55 * concentracoes[4]
    return massa_entrando, massa_saindo
