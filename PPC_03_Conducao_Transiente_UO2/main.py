"""
main.py

PPC3 - Condução de calor transiente 1D em uma placa de combustível nuclear (UO2)
com geração interna, por diferenças finitas, esquema implícito e algoritmo de
Thomas (L.U para matrizes tridiagonais).

O que este script faz (os números são os itens do enunciado do PPC):
    1. Sem geração (q = 0): compara o código com a solução exata por séries;
       a mesma malha e o mesmo passo de tempo são usados nos itens seguintes;
    2. Com geração: valida no regime permanente (solução analítica) e mostra
       o resultado do caso principal; o limite q -> 0 é o item 1;
    3. Estuda o refinamento da malha e do passo de tempo (ordem de convergência, no tempo e no espaço);
    4. Descreve a evolução térmica (constante de tempo, tempo para atingir o
       regime permanente);
    5. Imprime tudo no console e salva o relatório em outputs/resultados.txt.
       As figuras (item 3 do enunciado, visualização) são feitas por graficos.py.

Os dados físicos estão em problema_combustivel.py, o método em placa_transiente.py
(com algoritmo_thomas.py) e as soluções analíticas em solucoes_analiticas.py.

Como executar (dentro da pasta PPC_03_Conducao_Transiente_UO2):
    python main.py
"""

import os    # só para montar o caminho da pasta outputs

from problema_combustivel import (
    condutividade_termica, massa_especifica, calor_especifico, geracao_interna,
    difusividade_termica, meia_espessura, coeficiente_conveccao, temperatura_fluido,
    temperatura_inicial, biot_da_placa, temperatura_inicial_validacao,
    numero_de_nos, passo_de_tempo, tempo_total, numeros_da_malha,
)
from placa_transiente import simular
from solucoes_analiticas import raizes_autovalores, temperatura_exata, temperatura_estacionaria

# ---------------------------------------------------------------------------
# Configuração das análises
# ---------------------------------------------------------------------------
numero_de_termos_serie = 100          # termos da série da solução exata
instantes_tabela_erro = [0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 60.0]   # [s] erro da validação sem geração
tempo_de_corte_erro = 5.0             # [s] erro "depois do transiente inicial"
fatores_de_refinamento = (1, 2, 4)    # malha e passo: dx cai por 1/fator e dt por 1/fator^2
tempo_do_refinamento = 10.0           # [s] instante em que o erro do refinamento é medido
constantes_de_tempo_ate_permanente = 20.0   # a simulação longa dura isto vezes L^2/alpha
instantes_tabela_resultado = [0.0, 1.0, 3.0, 5.0, 10.0, 30.0, 60.0]   # [s] perfis do caso com geração
fracoes_do_degrau = [0.632, 0.95, 0.99]   # frações da subida de T_centro usadas para medir o tempo
# Ordens de convergência separadas (q = 0, erro em tempo_do_refinamento)
nos_para_ordem_no_tempo = 161         # malha fina, para o erro espacial ficar pequeno
passos_para_ordem_no_tempo = [0.2, 0.1, 0.05, 0.025, 0.0125]   # [s]
passo_para_ordem_no_espaco = 1e-4     # [s], passo pequeno, para o erro temporal ficar pequeno
nos_para_ordem_no_espaco = [6, 11, 21, 41]


def indice_do_tempo(tempo, passo):
    """Índice do passo de tempo mais próximo de `tempo` (os instantes são i * passo)."""
    return round(tempo / passo)


def erro_maximo(simulado, exato):
    """Maior |simulado - exato| entre os nós (listas de mesmo tamanho)."""
    return max(abs(a - b) for a, b in zip(simulado, exato))


def calcular_validacao_sem_geracao():
    """
    Roda o código completo com q = 0 e compara com a solução exata, passo a passo.

    Saídas:
        posicoes, tempos, historico : simulação
        autovalores                 : raízes usadas na série
        erros_por_passo             : erros_por_passo[i] = erro máximo no instante tempos[i]
                                      (i >= 1: a solução exata não vale em t = 0)
    """
    posicoes, tempos, historico = simular(0.0, temperatura_inicial_validacao, numero_de_nos,
                                          passo_de_tempo, tempo_total)
    autovalores = raizes_autovalores(biot_da_placa, numero_de_termos_serie)
    erros_por_passo = [None]   # t = 0 não tem solução exata
    # Erro máximo da malha em cada passo de tempo, contra a solução exata em série
    for i in range(1, len(tempos)):
        exata = temperatura_exata(posicoes, tempos[i], temperatura_inicial_validacao, autovalores)
        erros_por_passo.append(erro_maximo(historico[i], exata))
    return posicoes, tempos, historico, autovalores, erros_por_passo


def analise_parametros(autovalores):
    """Dados do problema, números adimensionais e escalas de tempo."""
    dx, fourier_malha, biot_malha = numeros_da_malha(numero_de_nos, passo_de_tempo)
    tempo_difusivo = meia_espessura ** 2 / difusividade_termica
    tau_dominante = tempo_difusivo / autovalores[0] ** 2
    centro_permanente = temperatura_estacionaria([0.0], geracao_interna)[0]
    superficie_permanente = temperatura_estacionaria([meia_espessura], geracao_interna)[0]
    return ["PPC3 - Condução transiente 1D em placa de UO2: diferenças finitas implícitas + Thomas",
            "", "=" * 78, "DADOS E NÚMEROS ADIMENSIONAIS", "=" * 78,
            f"k = {condutividade_termica} W/(m K) | rho = {massa_especifica:g} kg/m3 | cp = {calor_especifico:g} J/(kg K) | "
            f"q = {geracao_interna:.1e} W/m3",
            f"L = {meia_espessura * 1e3:g} mm | h = {coeficiente_conveccao:g} W/(m2 K) | T_inf = {temperatura_fluido:g} C | "
            f"T_inicial = {temperatura_inicial:g} C",
            f"alpha = k/(rho cp) = {difusividade_termica:.3e} m2/s",
            f"Malha: N = {numero_de_nos} nós, dx = {dx * 1e3:.3f} mm, dt = {passo_de_tempo} s, "
            f"t_total = {tempo_total:g} s",
            f"Fo (malha) = alpha dt/dx^2 = {fourier_malha:.3f}  (o esquema explícito exigiria Fo <= 0,5)",
            f"Bi (malha) = h dx/k = {biot_malha:.3f}   |   Bi (placa) = h L/k = {biot_da_placa:.2f}",
            f"Tempo difusivo L^2/alpha = {tempo_difusivo:.2f} s; primeiro autovalor l_1 = {autovalores[0]:.5f}; "
            f"constante de tempo dominante tau_1 = L^2/(alpha l_1^2) = {tau_dominante:.2f} s",
            f"Regime permanente previsto (analítico): T_centro = {centro_permanente:.2f} C, "
            f"T_superfície = {superficie_permanente:.2f} C"]


def analise_sem_geracao(posicoes, tempos, autovalores, erros_por_passo):
    """Item 1 (e limite q -> 0 do item 2): código com q = 0 x solução exata."""
    maior_erro = max(erro for erro in erros_por_passo[1:])
    tempo_do_maior = tempos[erros_por_passo.index(maior_erro)]
    erro_apos_corte = max(erro for tempo, erro in zip(tempos[1:], erros_por_passo[1:]) if tempo >= tempo_de_corte_erro)
    salto = temperatura_inicial_validacao - temperatura_fluido
    linhas = ["", "=" * 78,
              f"ITEM 1 - q = 0: numérico x solução exata por séries ({numero_de_termos_serie} termos), "
              f"T_i = {temperatura_inicial_validacao:g} C", "=" * 78,
              f"Erro máximo em t > 0: {maior_erro:.3f} C ({100.0 * maior_erro / salto:.2f}% de T_i - T_inf), em t = {tempo_do_maior:.2f} s",
              f"Erro máximo para t >= {tempo_de_corte_erro:g} s: {erro_apos_corte:.4f} C",
              "", f"{'t [s]':>8} | {'Fo placa':>9} | {'erro máx [C]':>13}", "-" * 38]
    # Uma linha da tabela de erros por instante (com o número de Fourier correspondente)
    for tempo in instantes_tabela_erro:
        i = indice_do_tempo(tempo, passo_de_tempo)
        fourier_placa = difusividade_termica * tempos[i] / meia_espessura ** 2
        linhas.append(f"{tempos[i]:>8.2f} | {fourier_placa:>9.4f} | {erros_por_passo[i]:>13.4f}")
    return linhas


def analise_regime_permanente():
    """Item 2: com geração, em t grande a solução numérica deve coincidir com a analítica."""
    tempo_longo = constantes_de_tempo_ate_permanente * meia_espessura ** 2 / difusividade_termica
    posicoes, tempos, historico = simular(geracao_interna, temperatura_inicial, numero_de_nos,
                                          passo_de_tempo, tempo_longo)
    analitica = temperatura_estacionaria(posicoes, geracao_interna)
    return ["", "=" * 78,
            f"ITEM 2 - Com geração (q = {geracao_interna:.1e} W/m3): regime permanente, t = {tempos[-1]:.0f} s "
            f"({constantes_de_tempo_ate_permanente:g} L^2/alpha)", "=" * 78,
            f"T_centro: numérico = {historico[-1][0]:.4f} C | analítico = {analitica[0]:.4f} C",
            f"T_superfície: numérico = {historico[-1][-1]:.4f} C | analítico = {analitica[-1]:.4f} C",
            f"Erro máximo ao longo da placa: {erro_maximo(historico[-1], analitica):.2e} C"]


def erro_da_simulacao(n_nos, passo, autovalores):
    """Erro máximo (q = 0) em tempo_do_refinamento para uma malha e um passo de tempo."""
    posicoes, tempos, historico = simular(0.0, temperatura_inicial_validacao, n_nos, passo, tempo_do_refinamento)
    exata = temperatura_exata(posicoes, tempos[-1], temperatura_inicial_validacao, autovalores)
    return erro_maximo(historico[-1], exata)


def analise_refinamento(autovalores):
    """Erro (q = 0) no instante tempo_do_refinamento ao refinar a malha e o passo de tempo."""
    linhas = ["", "=" * 78,
              f"REFINAMENTO (q = 0, erro máximo em t = {tempo_do_refinamento:g} s): dx cai por 1/f e dt por 1/f^2",
              "=" * 78, f"{'fator f':>8} | {'N':>4} | {'dt [s]':>9} | {'erro máx [C]':>13} | {'erro anterior / erro':>20}",
              "-" * 66]
    erro_anterior = None
    # Refina espaço e tempo juntos: o número de intervalos é multiplicado pelo fator e o passo é dividido pelo fator ao quadrado
    for fator in fatores_de_refinamento:
        n_nos = (numero_de_nos - 1) * fator + 1
        passo = passo_de_tempo / fator ** 2
        erro = erro_da_simulacao(n_nos, passo, autovalores)
        razao = f"{erro_anterior / erro:>20.2f}" if erro_anterior is not None else f"{'-':>20}"
        linhas.append(f"{fator:>8} | {n_nos:>4} | {passo:>9.5f} | {erro:>13.5f} | {razao}")
        erro_anterior = erro
    return linhas


def analise_ordens(autovalores):
    """Ordem do erro no tempo (passo variável, malha fina) e no espaço (malha variável, passo pequeno)."""
    linhas = ["", "=" * 78,
              f"ORDEM DE CONVERGÊNCIA NO TEMPO E NO ESPAÇO (q = 0, erro máximo em t = {tempo_do_refinamento:g} s)", "=" * 78,
              f"No tempo (N = {nos_para_ordem_no_tempo} fixo): dt cai à metade",
              f"{'dt [s]':>9} | {'erro máx [C]':>13} | {'erro anterior / erro':>20}", "-" * 50]
    erro_anterior = None
    # Ordem no tempo: diminui o passo com a malha fixa e compara erros sucessivos
    for passo in passos_para_ordem_no_tempo:
        erro = erro_da_simulacao(nos_para_ordem_no_tempo, passo, autovalores)
        razao = f"{erro_anterior / erro:>20.2f}" if erro_anterior is not None else f"{'-':>20}"
        linhas.append(f"{passo:>9.4f} | {erro:>13.5f} | {razao}")
        erro_anterior = erro
    linhas += ["", f"No espaço (dt = {passo_para_ordem_no_espaco:g} s fixo): dx cai à metade",
               f"{'N':>9} | {'erro máx [C]':>13} | {'erro anterior / erro':>20}", "-" * 50]
    erro_anterior = None
    # Ordem no espaço: refina a malha com o passo fixo e compara erros sucessivos
    for n_nos in nos_para_ordem_no_espaco:
        erro = erro_da_simulacao(n_nos, passo_para_ordem_no_espaco, autovalores)
        razao = f"{erro_anterior / erro:>20.2f}" if erro_anterior is not None else f"{'-':>20}"
        linhas.append(f"{n_nos:>9} | {erro:>13.5f} | {razao}")
        erro_anterior = erro
    return linhas


def analise_caso_principal(posicoes, tempos, historico):
    """Itens 2 e 4: resultado com geração (malha e passo do item 1) e escalas de tempo."""
    centro = [linha[0] for linha in historico]
    superficie = [linha[-1] for linha in historico]
    centro_permanente = temperatura_estacionaria([0.0], geracao_interna)[0]
    subida_total = centro_permanente - temperatura_inicial

    linhas = ["", "=" * 78, f"CASO PRINCIPAL - com geração, malha N = {numero_de_nos}, dt = {passo_de_tempo} s", "=" * 78,
              f"{'t [s]':>8} | {'T_centro [C]':>13} | {'T_superfície [C]':>17} | {'T_centro / T_perm':>18}", "-" * 66]
    # Uma linha da tabela por instante: centro, superfície e diferença entre eles
    for tempo in instantes_tabela_resultado:
        i = indice_do_tempo(tempo, passo_de_tempo)
        linhas.append(f"{tempos[i]:>8.1f} | {centro[i]:>13.3f} | {superficie[i]:>17.3f} | "
                      f"{100.0 * (centro[i] - temperatura_inicial) / subida_total:>17.2f}%")
    linhas.append(f"Em t = {tempos[-1]:.0f} s: T_centro = {centro[-1]:.2f} C, T_superfície = {superficie[-1]:.2f} C, "
                  f"gradiente centro-superfície = {centro[-1] - superficie[-1]:.2f} C")

    linhas += ["", "Tempo para T_centro completar uma fração da subida até o regime permanente (primeiro passo que atinge):"]
    # Para cada fração da subida total de temperatura (63,2%, 95% e 99%),
    for fracao in fracoes_do_degrau:
        # percorre a evolução do centro no tempo
        for tempo, temperatura in zip(tempos, centro):
            # até a primeira vez que a subida alcança essa fração
            if temperatura - temperatura_inicial >= fracao * subida_total:
                linhas.append(f"  {100.0 * fracao:>5.1f}% da subida: t = {tempo:.1f} s")
                break
    return linhas


def main():
    """Executa as análises, imprime o relatório e salva os arquivos."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    posicoes_v, tempos_v, _, autovalores, erros_por_passo = calcular_validacao_sem_geracao()
    posicoes, tempos, historico = simular(geracao_interna, temperatura_inicial, numero_de_nos,
                                          passo_de_tempo, tempo_total)

    relatorio = analise_parametros(autovalores)
    relatorio += analise_sem_geracao(posicoes_v, tempos_v, autovalores, erros_por_passo)
    relatorio += analise_regime_permanente()
    relatorio += analise_refinamento(autovalores)
    relatorio += analise_ordens(autovalores)
    relatorio += analise_caso_principal(posicoes, tempos, historico)

    texto = "\n".join(relatorio)
    print(texto)
    with open(os.path.join(pasta_de_saida, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
