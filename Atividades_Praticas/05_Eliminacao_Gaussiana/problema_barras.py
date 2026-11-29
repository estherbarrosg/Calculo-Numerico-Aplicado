"""
problema_barras.py

Definição do problema físico da atividade prática 05b (Condicionamento e
Pivoteamento Parcial): estrutura plana de barras articuladas, em equilíbrio
estático. Cada barra transmite só esforço axial F (positivo quando tracionada).

Nó com duas barras (sistema 2x2), com ângulos theta1 e theta2 medidos a partir
da vertical:

    | sin(theta1)  sin(theta2) | | F1 |     | Px |
    | cos(theta1)  cos(theta2) | | F2 | = - | Py |

Treliça com três nós e cinco barras (sistema 5x5), ver enunciado. A ordem das
equações é intencional: quando theta1 é muito pequeno, o primeiro pivô
sin(theta1) também é muito pequeno.

Este arquivo contém SOMENTE o problema (dados e equações), sem nenhum método
numérico. Os ângulos são dados em graus e convertidos para radianos aqui.
"""

import math

# ---------------------------------------------------------------------------
# Dados do problema (fornecidos no enunciado)
# ---------------------------------------------------------------------------
# Configurações angulares (nome, theta1 [graus], theta2 [graus])
configuracoes_angulares = [
    ("A: afastadas", 15.0, 65.0),
    ("B: próximas", 10.0, 10.1),
    ("C: quase paralelas", 0.01, 0.02),
]

angulo_phi = 45.0                                      # phi: ângulo da barra 4 abaixo da horizontal [graus]
forcas_referencia_2x2 = [100.0, -80.0]                 # F_ref do sistema 2x2 [N]
forcas_referencia_5x5 = [100.0, -80.0, 20.0, 35.0, 15.0]   # F_ref do sistema 5x5 [N]


def montar_matriz_2x2(theta1_graus, theta2_graus):
    """
    Matriz do equilíbrio do nó com duas barras.

    Entradas:
        theta1_graus, theta2_graus : ângulos das barras com a vertical [graus]

    Saída:
        matriz 2x2 como lista de listas: [[sin t1, sin t2], [cos t1, cos t2]]
    """
    seno1 = math.sin(math.radians(theta1_graus))
    seno2 = math.sin(math.radians(theta2_graus))
    cosseno1 = math.cos(math.radians(theta1_graus))
    cosseno2 = math.cos(math.radians(theta2_graus))
    return [[seno1, seno2],
            [cosseno1, cosseno2]]


def montar_matriz_5x5(theta1_graus, theta2_graus, phi_graus):
    """
    Matriz do equilíbrio da treliça de três nós e cinco barras.

    Entradas:
        theta1_graus, theta2_graus : ângulos das barras 1 e 2 com a vertical [graus]
        phi_graus                  : ângulo da barra 4 abaixo da horizontal [graus]

    Saída:
        matriz 5x5 como lista de listas
    """
    seno1 = math.sin(math.radians(theta1_graus))
    seno2 = math.sin(math.radians(theta2_graus))
    cosseno1 = math.cos(math.radians(theta1_graus))
    cosseno2 = math.cos(math.radians(theta2_graus))
    seno_phi = math.sin(math.radians(phi_graus))
    cosseno_phi = math.cos(math.radians(phi_graus))
    return [
        [seno1, seno2, 1.0, 0.0, 0.0],
        [cosseno1, cosseno2, 0.0, 0.0, 0.0],
        [0.0, 0.0, -1.0, cosseno_phi, 0.0],
        [0.0, 0.0, 0.0, -seno_phi, -1.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
    ]
