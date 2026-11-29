"""
problema_barra.py

Dados do PPC4: uma barra metálica aquecida por N aquecedores elétricos independentes,
com convecção lateral para o ambiente e extremidades isoladas. Este arquivo só traz
os dados, a malha e o perfil de temperatura desejado; nenhum método numérico.

Modelo (Tabela 3 do enunciado): a barra é dividida em N volumes de controle de largura
dx = L/N, com temperatura T_i no centro de cada volume (x_i = (i - 1/2) dx) e potência
Q_i [W] entregue ao volume i. As letras G e C do enunciado são condutâncias:

    G = k Ac / dx     condutância de condução entre volumes vizinhos      [W/K]
    C = h P dx        condutância de convecção de cada volume com o ar    [W/K]

Para a matriz do sistema térmico, veja modelo_termico.py.
"""

import math  # exp: forma do perfil desejado

# --- Geometria e propriedades (Tabela 3 do enunciado) ---
comprimento_barra = 0.30          # L [m]
condutividade_termica = 50.0      # k [W/(m K)]
area_secao = 1.0e-4               # Ac [m^2]
perimetro_secao = 0.040           # P [m]
coeficiente_conveccao = 20.0      # h [W/(m^2 K)], convecção lateral
temperatura_ambiente = 25.0       # T_inf [graus C]
numero_de_volumes = 20            # N: volumes de controle (um aquecedor em cada)

# --- Função objetivo ---
escala_temperatura = 60.0         # DT_ref [K]: torna o erro térmico adimensional
escala_potencia = 1.0             # Q_ref [W]: torna a potência adimensional
peso_base = 0.02                  # lambda do caso base
pesos_investigados = [0.001, 0.02, 0.2]   # lambdas do item 11 do enunciado

# --- Perfil de temperatura desejado (item 4): T_inf + 60 exp(-((x - L/2)/(0,20 L))^2) ---
amplitude_perfil_desejado = 60.0  # [K]
largura_relativa_perfil = 0.20    # largura do perfil, como fração de L

# --- Critérios de parada do método do aclive máximo (item 10) ---
tolerancia_gradiente = 1.0e-6     # para a norma euclidiana do gradiente
max_iteracoes = 10000


def grandezas_da_malha(n_volumes):
    """
    Grandezas que dependem só da malha.

    Entrada:
        n_volumes : número de volumes de controle N

    Saídas:
        largura_volume           : dx = L / N [m]
        condutancia_entre_volumes: G = k Ac / dx [W/K]
        condutancia_convectiva   : C = h P dx [W/K]
        posicoes                 : x_i = (i - 1/2) dx, centro de cada volume [m]
    """
    largura_volume = comprimento_barra / n_volumes
    condutancia_entre_volumes = condutividade_termica * area_secao / largura_volume
    condutancia_convectiva = coeficiente_conveccao * perimetro_secao * largura_volume
    posicoes = [(i + 0.5) * largura_volume for i in range(n_volumes)]
    return largura_volume, condutancia_entre_volumes, condutancia_convectiva, posicoes


def perfil_desejado(posicoes):
    """T_d(x) = T_inf + 60 exp(-((x - L/2)/(0,20 L))^2), avaliado nas posições dadas [graus C]."""
    largura = largura_relativa_perfil * comprimento_barra
    return [temperatura_ambiente
            + amplitude_perfil_desejado * math.exp(-((x - comprimento_barra / 2.0) / largura) ** 2)
            for x in posicoes]


# Grandezas do caso principal (usadas pelos outros módulos)
largura_volume, condutancia_entre_volumes, condutancia_convectiva, posicoes_dos_centros = \
    grandezas_da_malha(numero_de_volumes)
temperatura_desejada = perfil_desejado(posicoes_dos_centros)
