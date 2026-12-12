"""
problema_isolamento.py

Dados e função objetivo da Atividade Prática 07: espessura economicamente ótima do
isolamento térmico de uma tubulação. Este arquivo só traz o modelo físico e econômico;
os métodos de otimização estão em metodos_otimizacao.py.

Modelo (condução radial 1D em regime permanente, convecção externa; sem resistência da
parede metálica nem da película interna, sem radiação):

    R'cond(e) = ln((r1 + e)/r1) / (2 pi k)      resistência de condução [m K/W]
    R'conv(e) = 1 / (2 pi h (r1 + e))           resistência de convecção [m K/W]
    q'(e)     = (Ti - T_inf) / (R'cond + R'conv)  perda de calor por metro [W/m]

    C_E(e) = p_E (L q' t / 1000)                custo da energia perdida [R$]
    C_I(e) = c_I pi L ((r1 + e)^2 - r1^2)       custo instalado do isolante [R$]
    C(e)   = C_E(e) + C_I(e)                    função objetivo a minimizar [R$]

Como p_E e t são os parâmetros que se varia nos estudos paramétricos, eles NÃO ficam
como variáveis globais alteradas durante o programa: `criar_funcao_custo` devolve uma
função C(e) já com o p_E e o t desejados.

Funções para uso externo:
    perda_de_calor_por_comprimento(espessura)
    custo_de_energia(espessura, preco_energia, tempo_operacao)
    custo_do_isolante(espessura)
    custo_total(espessura, preco_energia, tempo_operacao)
    criar_funcao_custo(preco_energia, tempo_operacao)
    raio_critico()
"""

import math  # log e pi

# --- Dados físicos e geométricos (Tabela 1 do enunciado) ---
raio_externo_tubo = 0.040           # r1 [m]
comprimento_tubo = 20.0             # L [m]
temperatura_interface = 180.0       # Ti [graus C], na interface tubo-isolante
temperatura_ambiente = 40.0         # T_inf [graus C]
condutividade_isolante = 0.045      # k [W/(m K)]
coeficiente_conveccao = 12.0        # h [W/(m^2 K)], convecção externa

# --- Dados operacionais e econômicos ---
tempo_operacao_base = 30000.0       # t [h]
preco_energia_base = 0.70           # p_E [R$/kWh]
custo_isolante_por_volume = 9000.0  # c_I [R$/m^3]

# --- Intervalo admissível da espessura ---
espessura_minima = 0.0              # [m]
espessura_maxima = 0.12             # [m]


def perda_de_calor_por_comprimento(espessura):
    """
    q'(e) = (Ti - T_inf) / (R'cond + R'conv), em W por metro de tubulação.

    Entrada:
        espessura : e, espessura do isolante [m] (e >= 0)
    """
    # Espessura negativa não tem sentido físico
    if espessura < 0.0:
        raise ValueError("A espessura do isolante não pode ser negativa.")
    raio_externo = raio_externo_tubo + espessura
    resistencia_conducao = math.log(raio_externo / raio_externo_tubo) / (2.0 * math.pi * condutividade_isolante)
    resistencia_conveccao = 1.0 / (2.0 * math.pi * coeficiente_conveccao * raio_externo)
    return (temperatura_interface - temperatura_ambiente) / (resistencia_conducao + resistencia_conveccao)


def custo_de_energia(espessura, preco_energia, tempo_operacao):
    """C_E(e) = p_E L q'(e) t / 1000 [R$]; L q' está em W e t em h, por isso o 1000 (kWh)."""
    perda_total = comprimento_tubo * perda_de_calor_por_comprimento(espessura)   # [W]
    return preco_energia * perda_total * tempo_operacao / 1000.0


def custo_do_isolante(espessura):
    """C_I(e) = c_I pi L ((r1 + e)^2 - r1^2) [R$]: custo por volume de isolante instalado."""
    volume_do_isolante = math.pi * comprimento_tubo * ((raio_externo_tubo + espessura) ** 2 - raio_externo_tubo ** 2)
    return custo_isolante_por_volume * volume_do_isolante


def custo_total(espessura, preco_energia=preco_energia_base, tempo_operacao=tempo_operacao_base):
    """C(e) = C_E(e) + C_I(e) [R$]."""
    return custo_de_energia(espessura, preco_energia, tempo_operacao) + custo_do_isolante(espessura)


def criar_funcao_custo(preco_energia=preco_energia_base, tempo_operacao=tempo_operacao_base):
    """
    Devolve uma função C(e) de uma só variável, com p_E e t já fixados. É o que os métodos
    de otimização unidimensional recebem. Assim os estudos paramétricos mudam p_E e t sem
    alterar nenhuma variável global.
    """
    def funcao_custo(espessura):
        return custo_total(espessura, preco_energia, tempo_operacao)
    return funcao_custo


def raio_critico():
    """r_c = k / h [m]: raio de isolamento a partir do qual a perda de calor passa a diminuir."""
    return condutividade_isolante / coeficiente_conveccao
