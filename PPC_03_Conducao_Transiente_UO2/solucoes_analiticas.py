"""
solucoes_analiticas.py

Soluções analíticas do problema da placa de UO2, usadas SÓ para validar o
código numérico:

1. Sem geração (q = 0), transiente: solução exata por séries (eq. 59 do enunciado)

       theta(x*, Fo) = soma_n [ 4 sin(l_n) / (2 l_n + sin(2 l_n)) ] cos(l_n x*) exp(-l_n^2 Fo)

   com theta = (T - T_inf)/(T_i - T_inf), x* = x/L, Fo = alpha t / L^2 e os
   autovalores l_n dados por  l_n tan(l_n) = Bi  (equivale a l_n = Bi cot(l_n)).

2. Com geração, regime permanente (dT/dt = 0): integrando k T'' = -q com T'(0) = 0
   e -k T'(L) = h (T(L) - T_inf),

       T(x) = T_inf + q L / h + q (L^2 - x^2) / (2 k).

Funções para uso externo:
    raizes_autovalores(...)       primeiras raízes de l tan(l) = Bi
    temperatura_exata(...)        T(x, t) da série, para q = 0 e t > 0
    temperatura_estacionaria(...) T(x) em regime permanente com geração
"""

import math  # sin, cos, exp: funções matemáticas básicas

from problema_combustivel import (
    condutividade_termica, difusividade_termica, meia_espessura,
    coeficiente_conveccao, temperatura_fluido,
)

margem_do_intervalo = 1e-12   # afasta a bisseção dos extremos do intervalo (n pi e n pi + pi/2)
tolerancia_da_raiz = 1e-14    # largura do intervalo em que a bisseção para
max_iteracoes_bissecao = 200  # limite de iterações da bisseção em cada raiz


def raizes_autovalores(biot, n_termos):
    """
    Primeiras raízes l_n de l tan(l) = Bi, encontradas por bisseção.

    A n-ésima raiz (n = 0, 1, 2, ...) fica no intervalo (n pi, n pi + pi/2). A função
    F(l) = l sin(l) - Bi cos(l) tem as mesmas raízes e não tem a singularidade da
    tangente, então muda de sinal uma vez no intervalo.

    Entradas:
        biot     : Bi da placa, h L / k
        n_termos : quantas raízes calcular

    Saída:
        lista com n_termos raízes, em ordem crescente
    """
    def funcao(lambda_n):
        return lambda_n * math.sin(lambda_n) - biot * math.cos(lambda_n)

    raizes = []
    # Cada autovalor fica num intervalo conhecido (n pi, n pi + pi/2): acha um por vez
    for n in range(n_termos):
        limite_inferior = n * math.pi + margem_do_intervalo
        limite_superior = n * math.pi + math.pi / 2.0 - margem_do_intervalo
        f_inferior = funcao(limite_inferior)
        # Bisseção dentro do intervalo do autovalor n
        for _ in range(max_iteracoes_bissecao):
            ponto_medio = 0.5 * (limite_inferior + limite_superior)
            f_medio = funcao(ponto_medio)
            # A raiz está na metade em que a função muda de sinal
            if f_inferior * f_medio <= 0.0:
                limite_superior = ponto_medio
            else:
                limite_inferior = ponto_medio
                f_inferior = f_medio
            # Para quando o intervalo ficou menor que a tolerância
            if limite_superior - limite_inferior < tolerancia_da_raiz:
                break
        raizes.append(0.5 * (limite_inferior + limite_superior))
    return raizes


def temperatura_exata(posicoes, tempo, temperatura_inicial_uniforme, autovalores):
    """
    Solução exata por séries (q = 0), em t > 0. Não vale em t = 0 e exige
    temperatura_inicial_uniforme diferente de T_inf.

    Entradas:
        posicoes                     : posições x [m]
        tempo                        : t [s]
        temperatura_inicial_uniforme : T_i [graus C]
        autovalores                  : raízes de raizes_autovalores

    Saída:
        lista com T(x, t) [graus C] em cada posição
    """
    fourier = difusividade_termica * tempo / meia_espessura ** 2
    coeficientes = [4.0 * math.sin(l) / (2.0 * l + math.sin(2.0 * l)) for l in autovalores]

    temperaturas = []
    # Temperatura em cada posição da malha
    for x in posicoes:
        soma = 0.0
        # Soma os termos da série de autofunções (cossenos com decaimento exponencial)
        for coeficiente, lambda_n in zip(coeficientes, autovalores):
            soma += coeficiente * math.cos(lambda_n * x / meia_espessura) * math.exp(-lambda_n ** 2 * fourier)
        temperaturas.append(temperatura_fluido + soma * (temperatura_inicial_uniforme - temperatura_fluido))
    return temperaturas


def temperatura_estacionaria(posicoes, geracao):
    """Regime permanente com geração: T(x) = T_inf + q L / h + q (L^2 - x^2) / (2 k)."""
    return [temperatura_fluido + geracao * meia_espessura / coeficiente_conveccao
            + geracao * (meia_espessura ** 2 - x ** 2) / (2.0 * condutividade_termica)
            for x in posicoes]
