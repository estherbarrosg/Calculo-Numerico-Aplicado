"""
problema_tubulacoes.py

Definição do problema físico da atividade prática 03 (Newton-Raphson para
sistemas não lineares): divisão de uma vazão total Q entre dois ramos de
tubulação em paralelo, que ligam os mesmos pontos A e B.

Duas condições físicas devem valer ao mesmo tempo:
    1. conservação da vazão:         Q1 + Q2 = Q
    2. igualdade das perdas de carga: hL1 = hL2

As perdas de carga (Darcy-Weisbach + perdas localizadas) podem ser escritas
como hL = R * Q^2, com o coeficiente de resistência hidráulica

    R = (f*L/D + K) * 8 / (g * pi^2 * D^4)

Este arquivo contém SOMENTE o problema (dados e equações), sem nenhum método
numérico. O sistema de equações resulta em:

    F1(Q1, Q2) = Q1 + Q2 - Q          = 0
    F2(Q1, Q2) = R1*Q1^2 - R2*Q2^2    = 0
"""

import math  # usado para pi e para a raiz quadrada

# ---------------------------------------------------------------------------
# Parâmetros gerais (dados fornecidos no enunciado)
# ---------------------------------------------------------------------------
vazao_total = 0.050   # Q: vazão volumétrica total [m^3/s]
gravidade = 9.81      # g: aceleração da gravidade [m/s^2]

# ---------------------------------------------------------------------------
# Ramo 1: tubulação com perdas localizadas nos acessórios
# ---------------------------------------------------------------------------
comprimento_ramo1 = 30.0    # L1: comprimento [m]
diametro_ramo1 = 0.10       # D1: diâmetro [m]
fator_atrito_ramo1 = 0.020  # f1: fator de atrito de Darcy [adimensional]
k_localizado_ramo1 = 1.5    # K1: coeficiente de perda localizada [adimensional]

# ---------------------------------------------------------------------------
# Ramo 2: tubulação com acessórios e uma válvula parcialmente aberta
# ---------------------------------------------------------------------------
comprimento_ramo2 = 20.0    # L2: comprimento [m]
diametro_ramo2 = 0.08       # D2: diâmetro [m]
fator_atrito_ramo2 = 0.022  # f2: fator de atrito de Darcy [adimensional]
k_localizado_ramo2 = 1.0    # K2: coeficiente de perda localizada [adimensional]
k_valvula_ramo2 = 8.0       # Kv: perda localizada da válvula [adimensional]


def coeficiente_resistencia(comprimento, diametro, fator_atrito, k_localizado_total):
    """
    Coeficiente de resistência hidráulica R de um ramo, tal que hL = R * Q^2.

        R = (f*L/D + K) * 8 / (g * pi^2 * D^4)

    Entradas:
        comprimento        : comprimento da tubulação L [m]
        diametro           : diâmetro D [m]
        fator_atrito       : fator de atrito de Darcy f [adimensional]
        k_localizado_total : soma dos coeficientes de perda localizada K [adimensional]

    Saída:
        coeficiente de resistência R [s^2/m^5]
    """
    return ((fator_atrito * comprimento / diametro + k_localizado_total)
            * 8.0 / (gravidade * math.pi ** 2 * diametro ** 4))


# Coeficientes de resistência dos dois ramos [s^2/m^5]. No ramo 2, somam-se
# a perda localizada K2 e a da válvula Kv.
resistencia_ramo1 = coeficiente_resistencia(
    comprimento_ramo1, diametro_ramo1, fator_atrito_ramo1, k_localizado_ramo1)
resistencia_ramo2 = coeficiente_resistencia(
    comprimento_ramo2, diametro_ramo2, fator_atrito_ramo2,
    k_localizado_ramo2 + k_valvula_ramo2)


def velocidade_media(vazao, diametro):
    """
    Velocidade média em uma tubulação circular: U = 4*Q / (pi*D^2)

    Entradas:
        vazao    : vazão no ramo Q [m^3/s]
        diametro : diâmetro da tubulação D [m]

    Saída:
        velocidade média U [m/s]
    """
    return 4.0 * vazao / (math.pi * diametro ** 2)


def perda_de_carga(resistencia, vazao):
    """
    Perda de carga total de um ramo: hL = R * Q^2

    Entradas:
        resistencia : coeficiente de resistência do ramo R [s^2/m^5]
        vazao       : vazão no ramo Q [m^3/s]

    Saída:
        perda de carga hL [m]
    """
    return resistencia * vazao ** 2


def funcoes_sistema(vazao_ramo1, vazao_ramo2):
    """
    Resíduos do sistema não linear F(Q1, Q2) = 0.

        F1 = Q1 + Q2 - Q           (conservação da vazão)       [m^3/s]
        F2 = hL1 - hL2             (igualdade das perdas)       [m]

    Entradas:
        vazao_ramo1 : vazão Q1 no ramo 1 [m^3/s]
        vazao_ramo2 : vazão Q2 no ramo 2 [m^3/s]

    Saída:
        tupla (F1, F2)
    """
    f1 = vazao_ramo1 + vazao_ramo2 - vazao_total
    f2 = (perda_de_carga(resistencia_ramo1, vazao_ramo1)
          - perda_de_carga(resistencia_ramo2, vazao_ramo2))
    return f1, f2


def jacobiana_sistema(vazao_ramo1, vazao_ramo2):
    """
    Matriz Jacobiana do sistema, formada pelas derivadas parciais de F1 e F2:

        J = | dF1/dQ1  dF1/dQ2 |   =   | 1          1           |
            | dF2/dQ1  dF2/dQ2 |       | 2*R1*Q1   -2*R2*Q2     |

    Entradas:
        vazao_ramo1 : vazão Q1 no ramo 1 [m^3/s]
        vazao_ramo2 : vazão Q2 no ramo 2 [m^3/s]

    Saída:
        tupla (a, b, c, d) com os quatro elementos da matriz [[a, b], [c, d]]
    """
    a = 1.0                                    # dF1/dQ1
    b = 1.0                                    # dF1/dQ2
    c = 2.0 * resistencia_ramo1 * vazao_ramo1  # dF2/dQ1
    d = -2.0 * resistencia_ramo2 * vazao_ramo2  # dF2/dQ2
    return a, b, c, d


def vazoes_analiticas(sinal=1):
    """
    Solução em forma fechada do sistema, usada para validar o método numérico.

    A condição R1*Q1^2 = R2*Q2^2 dá Q1 = sinal * k * Q2, com k = sqrt(R2/R1).
    Junto com Q1 + Q2 = Q:

        Q2 = Q / (1 + sinal*k)        Q1 = Q - Q2

    Entrada:
        sinal : +1 para a solução física (os dois ramos no mesmo sentido);
                -1 para a outra solução matemática, sem sentido físico
                (escoamento invertido em um dos ramos)

    Saída:
        tupla (Q1, Q2) [m^3/s]
    """
    razao_vazoes = math.sqrt(resistencia_ramo2 / resistencia_ramo1)  # k = Q1/Q2
    vazao_ramo2 = vazao_total / (1.0 + sinal * razao_vazoes)
    vazao_ramo1 = vazao_total - vazao_ramo2
    return vazao_ramo1, vazao_ramo2
