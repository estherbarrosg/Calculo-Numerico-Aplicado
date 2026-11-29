"""
problema_combustivel.py

Dados físicos do PPC3: placa plana de combustível nuclear de dióxido de urânio
(UO2) com geração interna de energia, resfriada por convecção.

Geometria e contornos (meia placa, 0 <= x <= L, por simetria):

    x = 0  (centro)    : simetria adiabática, dT/dx = 0
    x = L  (superfície): convecção com o fluido, -k dT/dx = h (T - T_fluido)

Equação governante (eq. 62 do enunciado):

    dT/dt = alpha * d2T/dx2 + q / (rho * cp),     alpha = k / (rho * cp).

Este arquivo guarda só os dados e os números adimensionais da malha. O método
numérico está em placa_transiente.py e as soluções analíticas, usadas apenas
para validar, em solucoes_analiticas.py.

Funções para uso externo:
    numeros_da_malha(...)  dx, Fourier da malha e Biot da malha
"""

# --- Material: UO2, valores típicos de combustível de reator a água pressurizada ---
condutividade_termica = 4.0          # k [W/(m K)]
massa_especifica = 10500.0           # rho [kg/m^3]
calor_especifico = 300.0             # cp [J/(kg K)]
geracao_interna = 2.0e8              # q [W/m^3] (200 MW/m^3)
difusividade_termica = condutividade_termica / (massa_especifica * calor_especifico)  # alpha [m^2/s]

# --- Geometria e contorno ---
meia_espessura = 0.005               # L [m] (5 mm)
coeficiente_conveccao = 25000.0      # h [W/(m^2 K)], refrigerante líquido
temperatura_fluido = 300.0           # T_inf [graus C]
temperatura_inicial = 300.0          # temperatura uniforme em t = 0 [graus C]
biot_da_placa = coeficiente_conveccao * meia_espessura / condutividade_termica  # Bi = h L / k

# Na validação sem geração é preciso que a temperatura inicial seja diferente da do
# fluido (senão a solução é nula e não há o que comparar).
temperatura_inicial_validacao = temperatura_fluido + 300.0   # [graus C]

# --- Discretização do caso principal ---
numero_de_nos = 21                   # nós da malha em 0 <= x <= L
passo_de_tempo = 0.1                 # dt [s]
tempo_total = 60.0                   # tempo físico simulado [s]


def numeros_da_malha(n_nos, passo):
    """
    Números que governam o sistema linear de uma malha com n_nos nós e passo de tempo dt.

    Atenção: o Biot que entra na matriz é o da MALHA (h dx / k). O Biot da solução
    exata é o da PLACA (h L / k, `biot_da_placa`). Não confundir os dois.

    Saídas:
        dx             : espaçamento entre nós, L / (n_nos - 1) [m]
        fourier_malha  : Fo = alpha dt / dx^2
        biot_malha     : Bi = h dx / k
    """
    dx = meia_espessura / (n_nos - 1)
    fourier_malha = difusividade_termica * passo / dx ** 2
    biot_malha = coeficiente_conveccao * dx / condutividade_termica
    return dx, fourier_malha, biot_malha
