"""
modelo_termico.py

Modelo térmico da barra aquecida, função objetivo e gradiente (itens 1 a 7 do PPC4).

Sistema térmico (itens 2 e 3 do enunciado), em regime permanente:

    (G + C) T_1 - G T_2                      = Q_1 + C T_inf          (extremidade)
    -G T_{i-1} + (2G + C) T_i - G T_{i+1}    = Q_i + C T_inf          (interior)
    -G T_{N-1} + (G + C) T_N                 = Q_N + C T_inf          (extremidade)

ou, em forma matricial, A T = Q + C T_inf 1, com A tridiagonal, simétrica e definida
positiva (porque C > 0). Os três sistemas de cada iteração do aclive máximo usam a MESMA
matriz A, então ela é fatorada uma única vez (algoritmo de Thomas) e cada sistema
custa só as duas substituições. A inversa de A nunca é calculada.

Função objetivo (item 5) e gradiente (item 7), com r = T - T_d:

    J(Q)  = r.r / (2 DT_ref^2) + lambda Q.Q / (2 Q_ref^2)
    grad J = p + lambda Q / Q_ref^2,    com    A p = r / DT_ref^2

Funções para uso externo:
    preparar_sistema()                       monta e fatora A (uma vez)
    resolver(sistema, lado_direito)          resolve A x = lado_direito
    calcular_temperaturas(sistema, Q)        T para um vetor de potências Q
    funcao_objetivo(temperaturas, Q, lambda) J(Q)
    avaliar(sistema, Q, lambda)              T, J e o gradiente de J
"""

from algoritmo_thomas import thomas_fatorar, thomas_resolver
from operacoes_vetoriais import produto_escalar
from problema_barra import (
    comprimento_barra, condutividade_termica, area_secao, perimetro_secao,
    coeficiente_conveccao, temperatura_ambiente, numero_de_volumes, escala_temperatura,
    escala_potencia, condutancia_entre_volumes, condutancia_convectiva, temperatura_desejada,
)


def verificar_dados():
    """
    Interrompe o programa com ValueError se algum dado do problema for inválido. O raise
    dá uma mensagem clara em vez de deixar o erro aparecer só mais adiante.
    """
    # Todas as grandezas físicas precisam ser positivas
    for nome, valor in (("comprimento_barra", comprimento_barra),
                        ("condutividade_termica", condutividade_termica),
                        ("area_secao", area_secao),
                        ("perimetro_secao", perimetro_secao),
                        ("coeficiente_conveccao", coeficiente_conveccao),
                        ("escala_temperatura", escala_temperatura),
                        ("escala_potencia", escala_potencia)):
        # Grandeza nula ou negativa não tem sentido físico
        if valor <= 0:
            raise ValueError(f"O parâmetro '{nome}' deve ser positivo.")
    # A barra precisa de pelo menos dois volumes
    if numero_de_volumes < 2 or int(numero_de_volumes) != numero_de_volumes:
        raise ValueError("O número de volumes deve ser um inteiro >= 2.")


def montar_matriz(n_volumes, condutancia_g, condutancia_c):
    """
    Diagonais e (inferior), f (principal) e g (superior) da matriz A.

    A diagonal principal vale 2G + C no interior e G + C nas extremidades, que têm um
    só vizinho por causa do isolamento térmico; as diagonais vizinhas valem -G.
    """
    e = [-condutancia_g] * n_volumes
    f = [2.0 * condutancia_g + condutancia_c] * n_volumes
    g = [-condutancia_g] * n_volumes
    e[0] = 0.0                                  # e[0] e g[n-1] não são usados
    g[n_volumes - 1] = 0.0
    f[0] = condutancia_g + condutancia_c
    f[n_volumes - 1] = condutancia_g + condutancia_c
    return e, f, g


def preparar_sistema():
    """
    Verifica os dados, monta A e faz a decomposição L.U de Thomas, uma única vez.

    Saída:
        sistema : tupla (e_lu, f_lu, g), o que thomas_resolver precisa
    """
    verificar_dados()
    e, f, g = montar_matriz(numero_de_volumes, condutancia_entre_volumes, condutancia_convectiva)
    e_lu, f_lu = thomas_fatorar(e, f, g)
    return e_lu, f_lu, g


def resolver(sistema, lado_direito):
    """Resolve A x = lado_direito pelas substituições do algoritmo de Thomas."""
    e_lu, f_lu, g = sistema
    return thomas_resolver(e_lu, f_lu, g, lado_direito)


def calcular_temperaturas(sistema, potencias):
    """Resolve A T = Q + C T_inf 1 e devolve as temperaturas T_i [graus C]."""
    # O vetor de potências precisa ter uma componente por volume
    if len(potencias) != numero_de_volumes:
        raise ValueError(f"O vetor de potências precisa ter {numero_de_volumes} componentes.")
    lado_direito = [q + condutancia_convectiva * temperatura_ambiente for q in potencias]
    return resolver(sistema, lado_direito)


def funcao_objetivo(temperaturas, potencias, peso_lambda):
    """J(Q) = r.r / (2 DT_ref^2) + lambda Q.Q / (2 Q_ref^2), com r = T - T_d (adimensional)."""
    residuos = [t - td for t, td in zip(temperaturas, temperatura_desejada)]
    termo_termico = 0.5 * produto_escalar(residuos, residuos) / escala_temperatura ** 2
    termo_potencia = 0.5 * peso_lambda * produto_escalar(potencias, potencias) / escala_potencia ** 2
    return termo_termico + termo_potencia


def avaliar(sistema, potencias, peso_lambda):
    """
    Temperaturas, função objetivo e gradiente para um vetor de potências.

    Resolve dois sistemas com Thomas: um para T e outro para o vetor auxiliar p.

    Entradas:
        sistema    : resultado de preparar_sistema
        potencias  : Q [W]
        peso_lambda: lambda da penalização (adimensional)

    Saídas:
        temperaturas : T [graus C]
        j            : J(Q) (adimensional)
        gradiente    : grad J, derivada de J em relação a cada Q_i
    """
    temperaturas = calcular_temperaturas(sistema, potencias)
    residuos = [t - td for t, td in zip(temperaturas, temperatura_desejada)]
    j = funcao_objetivo(temperaturas, potencias, peso_lambda)
    p = resolver(sistema, [r / escala_temperatura ** 2 for r in residuos])    # A p = r / DT_ref^2
    gradiente = [pi + peso_lambda * q / escala_potencia ** 2 for pi, q in zip(p, potencias)]
    return temperaturas, j, gradiente
