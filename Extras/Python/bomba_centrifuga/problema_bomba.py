# -*- coding: utf-8 -*-
"""
problema_bomba.py

Dados e modelo físico da seleção e operação de uma bomba centrífuga. Este módulo não
contém nenhum método numérico: só os ensaios do fabricante e as funções do modelo
(rendimento, alturas da bomba e da instalação, consumo específico de energia).

Unidades: Q em m³/h | alturas em m | rendimento em fração (0 a 1) dentro das contas e
em % apenas na hora de imprimir | consumo específico em kWh/m³.
"""

# ==============================================================================
# DADOS GERAIS E CONSTANTES DO PROBLEMA
# ==============================================================================
desnivel_padrao = 25.0       # H0: desnível estático da instalação [m]
coeficiente_perdas = 0.0065  # K: coeficiente de perdas da tubulação [m/(m³/h)²]
massa_especifica = 1000.0    # massa específica da água [kg/m³]
gravidade = 9.81             # aceleração da gravidade [m/s²]
rendimento_minimo = 0.60     # rendimento mínimo aceitável (fração)

# Ensaios do fabricante, NA ORDEM DA TABELA 1: (Q em m³/h, rendimento em fração)
ensaios = [
    (0.0, 0.0),     # Ensaio 1: Q = 0  -> eta = 0,0 %
    (20.0, 0.426),  # Ensaio 2: Q = 20 -> eta = 42,6 %
    (40.0, 0.767),  # Ensaio 3: Q = 40 -> eta = 76,7 %
    (60.0, 0.511),  # Ensaio 4: Q = 60 -> eta = 51,1 %
]


# ==============================================================================
# FUNÇÕES DO MODELO (usadas em várias questões)
# ==============================================================================
def rendimento(vazao, coeficientes):
    """Rendimento eta(Q) em fração.

    coeficientes = [a3, a2, a1, a0], na ordem das incógnitas do sistema da Questão 1.
    """
    return (coeficientes[0] * vazao**3 + coeficientes[1] * vazao**2
            + coeficientes[2] * vazao + coeficientes[3])


def altura_bomba(vazao):
    """Altura fornecida pela bomba, Hb(Q) [m]."""
    return 52 - 0.0040 * (vazao**2)


def altura_instalacao(vazao, desnivel=desnivel_padrao):
    """Altura exigida pela instalação, Hs(Q) = H0 + K Q² [m].

    O argumento desnivel permite mudar H0 no estudo paramétrico da Questão 6.
    """
    return desnivel + coeficiente_perdas * (vazao**2)


def consumo_especifico(vazao, coeficientes, desnivel=desnivel_padrao):
    """Consumo específico de energia e(Q) = rho g Hs / (eta * 3,6e6) [kWh/m³]."""
    altura = altura_instalacao(vazao, desnivel)
    eta = rendimento(vazao, coeficientes)
    # Rendimento nulo (ou negativo): consumo "infinito", o que evita dividir por zero
    if eta <= 0:
        return float('inf')
    return (massa_especifica * gravidade * altura) / (eta * 3.6e6)


def residuo_operacao(vazao, desnivel=desnivel_padrao):
    """f(Q) = Hb(Q) - Hs(Q). No ponto de operação da instalação, f = 0."""
    return altura_bomba(vazao) - altura_instalacao(vazao, desnivel)


def derivada_residuo_operacao(vazao):
    """f'(Q), deduzida à mão: Hb' = -2 * 0,0040 * Q e Hs' = 2 * K * Q."""
    return -2 * 0.0040 * vazao - 2 * coeficiente_perdas * vazao
