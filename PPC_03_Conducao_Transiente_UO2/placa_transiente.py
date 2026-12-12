"""
placa_transiente.py

Diferenças finitas com esquema IMPLÍCITO no tempo para a condução de calor
transiente 1D na meia placa de UO2, com geração interna.

Discretização (eqs. 66 a 71 do enunciado). A malha tem n nós, do nó 0 (centro)
ao nó n-1 (superfície). Com Fo = alpha dt / dx^2 e A = q dt / (rho cp):

    nós internos : (1 + 2Fo) T_m - Fo (T_{m-1} + T_{m+1}) = T_m(anterior) + A
    nó 0 (centro, simetria): (1 + 2Fo) T_0 - 2Fo T_1 = T_0(anterior) + A
    nó n-1 (superfície, convecção, balanço de energia no meio volume):
        (1 + 2Fo + 2Fo Bi) T_{n-1} - 2Fo T_{n-2} = T_{n-1}(anterior) + 2Fo Bi T_inf + A

Em cada passo de tempo resolve-se o sistema tridiagonal [A]{T} = {b}. A matriz
não muda no tempo; só {b} muda. Por isso ela é fatorada uma vez (Thomas) e a
cada passo só se fazem as duas substituições.

Nota sobre o termo de geração: no enunciado aparece A = q / (rho cp), mas a eq. (66)
multiplicada por dt dá A = q dt / (rho cp), com unidade de temperatura (graus C).
É a forma usada aqui, e a validação em regime permanente confirma a escolha.

Funções para uso externo:
    simular(...)  evolui a temperatura de t = 0 até t_final
"""

from algoritmo_thomas import thomas_fatorar, thomas_resolver
from problema_combustivel import (
    condutividade_termica, massa_especifica, calor_especifico, meia_espessura,
    temperatura_fluido, coeficiente_conveccao, numeros_da_malha,
)


def verificar_entradas(n_nos, passo, tempo_final, geracao):
    """
    Interrompe o programa com ValueError se algum dado for inválido. O raise
    mostra uma mensagem clara em vez de deixar o erro aparecer só mais adiante.
    """
    # Todas as propriedades físicas precisam ser positivas
    for nome, valor in (("condutividade_termica", condutividade_termica),
                        ("massa_especifica", massa_especifica),
                        ("calor_especifico", calor_especifico),
                        ("meia_espessura", meia_espessura),
                        ("coeficiente_conveccao", coeficiente_conveccao)):
        # Propriedade nula ou negativa não tem sentido físico
        if valor <= 0:
            raise ValueError(f"O parâmetro '{nome}' deve ser positivo.")
    # O número de nós precisa ser inteiro e pelo menos 3
    if n_nos < 3 or int(n_nos) != n_nos:
        raise ValueError("O número de nós deve ser um inteiro >= 3.")
    # O passo de tempo precisa ser positivo
    if passo <= 0:
        raise ValueError("O passo de tempo deve ser positivo.")
    # O tempo total precisa conter pelo menos um passo
    if tempo_final < passo:
        raise ValueError("O tempo total não pode ser menor que o passo de tempo.")
    # Geração interna negativa (sumidouro) não faz parte do problema
    if geracao < 0:
        raise ValueError("A geração interna não pode ser negativa.")


def montar_matriz(n_nos, fourier_malha, biot_malha):
    """
    Diagonais e, f, g da matriz [A] (eqs. 69, 70 e 71 do enunciado), válidas para todos os passos.

    Saídas:
        e, f, g : diagonais inferior, principal e superior (n_nos posições cada)
    """
    e = [-fourier_malha] * n_nos
    f = [1.0 + 2.0 * fourier_malha] * n_nos
    g = [-fourier_malha] * n_nos

    # Nó 0 (centro, adiabático): o vizinho "espelhado" dobra o termo da direita
    e[0] = 0.0
    g[0] = -2.0 * fourier_malha
    # Nó n-1 (superfície, convecção): balanço de energia no meio volume
    e[n_nos - 1] = -2.0 * fourier_malha
    f[n_nos - 1] = 1.0 + 2.0 * fourier_malha + 2.0 * fourier_malha * biot_malha
    g[n_nos - 1] = 0.0
    return e, f, g


def montar_termos_independentes(temperaturas, fourier_malha, biot_malha, geracao, passo):
    """
    Vetor {b} calculado com as temperaturas do instante anterior.

    Entradas:
        temperaturas  : T no passo p, nó a nó [graus C]
        fourier_malha : Fo = alpha dt / dx^2
        biot_malha    : Bi = h dx / k
        geracao       : q [W/m^3]
        passo         : dt [s]

    Saída:
        b : T_m + A em todos os nós, e na superfície mais 2 Fo Bi T_inf
    """
    # Termo de geração por passo: A = q dt / (rho cp), em graus C. É igual a Fo q dx^2 / k,
    # que é a forma que aparece no balanço de energia do nó da superfície (eq. 70).
    termo_geracao = geracao * passo / (massa_especifica * calor_especifico)
    b = [temperatura + termo_geracao for temperatura in temperaturas]
    b[-1] += 2.0 * fourier_malha * biot_malha * temperatura_fluido
    return b


def simular(geracao, temperatura_inicial_uniforme, n_nos, passo, tempo_final):
    """
    Evolui a temperatura de t = 0 até tempo_final com o esquema implícito.

    Entradas:
        geracao                      : q [W/m^3]
        temperatura_inicial_uniforme : T em t = 0 [graus C]
        n_nos                        : número de nós da malha
        passo                        : dt [s]
        tempo_final                  : tempo simulado [s]

    Saídas:
        posicoes   : posicoes[j], posição do nó j a partir do centro [m]
        tempos     : tempos[i], instante do passo i [s]
        historico  : historico[i][j], temperatura no instante i, nó j [graus C]
    """
    verificar_entradas(n_nos, passo, tempo_final, geracao)
    dx, fourier_malha, biot_malha = numeros_da_malha(n_nos, passo)

    e, f, g = montar_matriz(n_nos, fourier_malha, biot_malha)
    e_lu, f_lu = thomas_fatorar(e, f, g)    # a matriz não muda: fatora uma única vez

    # round() evita o erro de arredondamento que int(tempo_final / passo) poderia dar
    numero_de_passos = max(1, round(tempo_final / passo))

    temperaturas = [temperatura_inicial_uniforme] * n_nos
    historico = [temperaturas[:]]
    # Cada passo de tempo resolve um sistema tridiagonal com a mesma matriz já fatorada
    for _ in range(numero_de_passos):
        b = montar_termos_independentes(temperaturas, fourier_malha, biot_malha, geracao, passo)
        temperaturas = thomas_resolver(e_lu, f_lu, g, b)
        historico.append(temperaturas[:])

    posicoes = [j * dx for j in range(n_nos)]
    tempos = [i * passo for i in range(numero_de_passos + 1)]
    return posicoes, tempos, historico
