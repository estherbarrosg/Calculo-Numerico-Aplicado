"""
problema_canal_trapezoidal.py

Definição do problema físico da atividade prática 04 (Método de Müller):
profundidade crítica em um canal aberto de seção trapezoidal.

O escoamento é crítico quando o número de Froude vale 1, o que equivale a

    Q^2 * T / (g * A^3) = 1

com a área molhada A(H) = b*H + z*H^2 e a largura da superfície livre
T(H) = b + 2*z*H. Substituindo e expandindo, a profundidade crítica Hc é raiz
de um polinômio de sexta ordem:

    g z^3 H^6 + 3 g b z^2 H^5 + 3 g b^2 z H^4 + g b^3 H^3 - 2 Q^2 z H - Q^2 b = 0

Este arquivo contém SOMENTE o problema (dados e equações), sem nenhum método
numérico. As funções recebem b, z e g como parâmetros (além de H e Q), pois a
vazão Q muda no estudo de diferentes vazões.
"""

# ---------------------------------------------------------------------------
# Parâmetros do canal (dados fornecidos no enunciado)
# ---------------------------------------------------------------------------
largura_fundo_canal = 4.0        # b: largura de fundo [m]
inclinacao_lateral_canal = 1.5   # z: avanço horizontal da parede por unidade de altura [adimensional]
aceleracao_gravidade = 9.81      # g: aceleração da gravidade [m/s^2]


def area_molhada(profundidade, largura_fundo, inclinacao_lateral):
    """
    Área molhada da seção trapezoidal: A(H) = b*H + z*H^2

    Entradas:
        profundidade       : profundidade da água H [m]
        largura_fundo      : largura de fundo b [m]
        inclinacao_lateral : inclinação lateral z (z : 1) [adimensional]

    Saída:
        área molhada A [m^2]
    """
    return (largura_fundo * profundidade
            + inclinacao_lateral * profundidade ** 2)


def largura_superficie(profundidade, largura_fundo, inclinacao_lateral):
    """
    Largura da superfície livre: T(H) = b + 2*z*H

    Entradas e saída: como em area_molhada(); a saída é a largura T [m].
    """
    return largura_fundo + 2.0 * inclinacao_lateral * profundidade


def coeficientes_polinomio(vazao, largura_fundo, inclinacao_lateral, gravidade):
    """
    Coeficientes do polinômio de sexta ordem cuja raiz é a profundidade crítica.

        f(H) = a6*H^6 + a5*H^5 + a4*H^4 + a3*H^3 + a2*H^2 + a1*H + a0

    Entradas:
        vazao              : vazão volumétrica Q [m^3/s]
        largura_fundo      : largura de fundo b [m]
        inclinacao_lateral : inclinação lateral z [adimensional]
        gravidade          : aceleração da gravidade g [m/s^2]

    Saída:
        tupla (a6, a5, a4, a3, a2, a1, a0). O coeficiente a2 é sempre nulo.
    """
    a6 = gravidade * inclinacao_lateral ** 3
    a5 = 3.0 * gravidade * largura_fundo * inclinacao_lateral ** 2
    a4 = 3.0 * gravidade * largura_fundo ** 2 * inclinacao_lateral
    a3 = gravidade * largura_fundo ** 3
    a2 = 0.0
    a1 = -2.0 * vazao ** 2 * inclinacao_lateral
    a0 = -vazao ** 2 * largura_fundo
    return a6, a5, a4, a3, a2, a1, a0


def funcao_polinomial(profundidade, vazao, largura_fundo, inclinacao_lateral, gravidade):
    """
    Valor do polinômio f(H) cuja raiz é a profundidade crítica.

    Usa a regra de Horner, que calcula o polinômio com uma multiplicação e uma
    soma por coeficiente. Funciona também para H complexo.

    Entradas:
        profundidade       : profundidade H [m] (pode ser complexa)
        vazao              : vazão volumétrica Q [m^3/s]
        largura_fundo      : largura de fundo b [m]
        inclinacao_lateral : inclinação lateral z [adimensional]
        gravidade          : aceleração da gravidade g [m/s^2]

    Saída:
        f(H)
    """
    resultado = 0.0
    # Método de Horner: avalia o polinômio do coeficiente de maior grau para o de menor
    for coeficiente in coeficientes_polinomio(vazao, largura_fundo,
                                              inclinacao_lateral, gravidade):
        resultado = resultado * profundidade + coeficiente
    return resultado


def funcao_forma_fatorada(profundidade, vazao, largura_fundo, inclinacao_lateral, gravidade):
    """
    A mesma função na forma não expandida: f(H) = g*A^3 - Q^2*T.

    Serve para conferir a expansão do polinômio (validação).

    Entradas e saída: como em funcao_polinomial().
    """
    area = area_molhada(profundidade, largura_fundo, inclinacao_lateral)
    largura = largura_superficie(profundidade, largura_fundo, inclinacao_lateral)
    return gravidade * area ** 3 - vazao ** 2 * largura


def froude_ao_quadrado(profundidade, vazao, largura_fundo, inclinacao_lateral, gravidade):
    """
    Quadrado do número de Froude: Fr^2 = Q^2 * T / (g * A^3)

    No escoamento crítico, Fr^2 = 1.

    Entradas:
        profundidade       : profundidade H [m]
        vazao              : vazão volumétrica Q [m^3/s]
        largura_fundo      : largura de fundo b [m]
        inclinacao_lateral : inclinação lateral z [adimensional]
        gravidade          : aceleração da gravidade g [m/s^2]

    Saída:
        Fr^2 [adimensional]
    """
    area = area_molhada(profundidade, largura_fundo, inclinacao_lateral)
    largura = largura_superficie(profundidade, largura_fundo, inclinacao_lateral)
    return vazao ** 2 * largura / (gravidade * area ** 3)
