"""
main_barras.py

Atividade prática 05b - Condicionamento e Pivoteamento Parcial em uma estrutura
de barras.

O que este script faz:
    1. Parte 1 (sistema 2x2): módulo do determinante, número de condição e
       sensibilidade às cargas das configurações A, B e C;
    2. Parte 2 (sistema 5x5): resolve os cenários A e C com eliminação ingênua e
       com pivoteamento parcial, mostrando pivôs, trocas de linhas, erro e resíduo;
    3. Repete o cenário com aritmética de precisão reduzida (4 e 6 algarismos);
    4. Investiga a sensibilidade a uma perturbação de +0,01 N em b;
    5. Compara o custo (FLOPs) das duas versões;
    6. Mostra o que acontece quando theta1 = theta2;
    7. Imprime tudo no console e salva o mesmo relatório em outputs/resultados_barras.txt.

O problema físico está em problema_barras.py e os métodos em sistemas_lineares.py.

Como executar (dentro da pasta 05_Eliminacao_Gaussiana):
    python main_barras.py
"""

import math

from problema_barras import (
    configuracoes_angulares,
    angulo_phi,
    forcas_referencia_2x2,
    forcas_referencia_5x5,
    montar_matriz_2x2,
    montar_matriz_5x5,
)
from sistemas_lineares import (
    eliminacao_ingenua,
    eliminacao_pivoteamento_parcial,
    produto_matriz_vetor,
    residuo,
    norma_infinito,
    numero_condicao_infinito_2x2,
    formatar_sistema,
)
from relatorio import imprimir_e_salvar

# ---------------------------------------------------------------------------
# Configuração (dados de entrada da atividade)
# ---------------------------------------------------------------------------
# Um pivô é considerado nulo se |pivô| <= tolerancia_pivo * (maior |A_ij|).
# O critério é relativo, para valer em qualquer escala ou unidade da matriz.
tolerancia_pivo = 1e-12

perturbacao = 0.01                         # perturbação em b [N]
precisoes_reduzidas = [4, 6]               # algarismos significativos simulados
indice_perturbado_pedido = 1               # componente perturbada pelo enunciado (b2)
indice_perturbado_extra = 0                # componente extra (b1), para comparação

# Cenários do sistema 5x5: configurações A e C (posições 0 e 2 da lista)
cenarios_5x5 = [configuracoes_angulares[0], configuracoes_angulares[2]]


def formatar_trocas(etapas):
    """
    Resume as trocas de linhas realizadas pelo pivoteamento.

    Entrada:
        etapas : lista de tuplas devolvida pela eliminação (k, p, pivô, A, b)

    Saída:
        texto com as trocas, ou "nenhuma troca"
    """
    trocas = [f"coluna {k}: linha {k} <-> linha {p}" for k, p, _, _, _ in etapas if p != k]
    return "; ".join(trocas) if trocas else "nenhuma troca"


def resumir_execucao(titulo, solucao, etapas, mult_div, soma_sub,
                     matriz_original, vetor_b_original, forcas_referencia):
    """
    Resume uma execução da eliminação: forças calculadas, erro, resíduo, trocas
    de linhas e contagem de operações.

    Entradas:
        titulo                           : nome da execução
        solucao, etapas, mult_div, soma_sub : saídas da eliminação
        matriz_original, vetor_b_original   : sistema ORIGINAL (para o resíduo)
        forcas_referencia                : F_ref, usado só para medir o erro

    Saída:
        lista de strings
    """
    linhas = [titulo]
    # Eliminação interrompida (pivô nulo): não há solução para mostrar
    if solucao is None:
        linhas.append("  Pivô nulo ou desprezível detectado: o sistema não pode ser resolvido.")
        return linhas

    erro = norma_infinito([solucao[i] - forcas_referencia[i] for i in range(len(solucao))])
    norma_residuo = norma_infinito(residuo(matriz_original, solucao, vetor_b_original))
    forcas_texto = ", ".join(f"{valor:.6f}" for valor in solucao)
    linhas.append(f"  F calculado [N]: [{forcas_texto}]")
    linhas.append(f"  Erro máximo em relação a F_ref: {erro:.3e} N")
    linhas.append(f"  Resíduo (norma infinito): {norma_residuo:.3e}")
    linhas.append(f"  Trocas de linhas: {formatar_trocas(etapas)}")
    linhas.append(f"  FLOPs: {mult_div} multiplicações/divisões + {soma_sub} somas/subtrações "
                  f"= {mult_div + soma_sub}")
    return linhas


def variacao_por_perturbacao(matriz, vetor_b, indice, valor_perturbacao):
    """
    Perturba UMA componente de b, resolve de novo com pivoteamento parcial e
    mede quanto a solução variou.

    Entradas:
        matriz, vetor_b   : sistema original
        indice            : componente de b que recebe a perturbação (a partir de 0)
        valor_perturbacao : valor somado a essa componente [N]

    Saída:
        norma infinito da variação da solução, ||dF||
    """
    solucao_base, _, _, _ = eliminacao_pivoteamento_parcial(matriz, vetor_b, tolerancia_pivo)
    vetor_b_perturbado = vetor_b[:]
    vetor_b_perturbado[indice] += valor_perturbacao
    solucao_perturbada, _, _, _ = eliminacao_pivoteamento_parcial(
        matriz, vetor_b_perturbado, tolerancia_pivo)
    return norma_infinito([solucao_perturbada[i] - solucao_base[i]
                           for i in range(len(vetor_b))])


def secao_parte1():
    """Parte 1: determinante, número de condição e sensibilidade do sistema 2x2."""
    linhas = [
        "PARTE 1 - SISTEMA 2x2: DETERMINANTE, CONDICIONAMENTO E SENSIBILIDADE",
        "",
        f"{'Configuração':<20} | {'|det|':>10} | {'|sen(t1-t2)|':>12} | {'cond':>9} | "
        f"{'dF (dp_y)':>10} | {'dF (dp_x)':>10}",
        "-" * 86,
    ]
    # Resolve o sistema 2x2 para cada configuração de ângulos e compara os dois métodos
    for nome, theta1, theta2 in configuracoes_angulares:
        matriz = montar_matriz_2x2(theta1, theta2)
        vetor_b = produto_matriz_vetor(matriz, forcas_referencia_2x2)
        determinante = matriz[0][0] * matriz[1][1] - matriz[0][1] * matriz[1][0]
        seno_diferenca = math.sin(math.radians(theta1 - theta2))

        # Perturbar p_y em +0,01 N altera b_y em -0,01 N; o módulo da variação
        # de F é o mesmo, então perturbamos b diretamente.
        variacao_y = variacao_por_perturbacao(matriz, vetor_b, 1, perturbacao)
        variacao_x = variacao_por_perturbacao(matriz, vetor_b, 0, perturbacao)

        linhas.append(f"{nome:<20} | {abs(determinante):10.3e} | {abs(seno_diferenca):12.3e} | "
                      f"{numero_condicao_infinito_2x2(matriz):9.3e} | "
                      f"{variacao_y:10.3e} | {variacao_x:10.3e}")

    linhas.append("")
    linhas.append(f"dF (dp_y): variação de F para +{perturbacao} N na componente vertical "
                  f"(pedido no enunciado).")
    linhas.append(f"dF (dp_x): variação de F para +{perturbacao} N na componente horizontal "
                  f"(extra, para comparação).")
    return linhas


def secao_cenarios():
    """Parte 2: cenários A e C no sistema 5x5, eliminação ingênua x pivoteamento."""
    linhas = ["PARTE 2 - SISTEMA 5x5: ELIMINAÇÃO INGÊNUA x PIVOTEAMENTO PARCIAL", ""]
    # Repete a análise do sistema 5x5 em cada cenário de ângulos
    for nome, theta1, theta2 in cenarios_5x5:
        matriz = montar_matriz_5x5(theta1, theta2, angulo_phi)
        vetor_b = produto_matriz_vetor(matriz, forcas_referencia_5x5)

        linhas.append(f"CENÁRIO {nome} (theta1 = {theta1} graus, theta2 = {theta2} graus, "
                      f"phi = {angulo_phi} graus)")
        linhas.append("")
        linhas.append("Sistema [A | b], com b = A * F_ref:")
        linhas.extend(formatar_sistema(matriz, vetor_b))
        linhas.append("")

        resultado_ingenuo = eliminacao_ingenua(matriz, vetor_b, tolerancia_pivo)
        linhas.extend(resumir_execucao("Eliminação ingênua", *resultado_ingenuo,
                                       matriz, vetor_b, forcas_referencia_5x5))
        linhas.append("")

        solucao, etapas, mult_div, soma_sub = eliminacao_pivoteamento_parcial(
            matriz, vetor_b, tolerancia_pivo)
        linhas.extend(resumir_execucao("Eliminação com pivoteamento parcial", solucao, etapas,
                                       mult_div, soma_sub, matriz, vetor_b,
                                       forcas_referencia_5x5))
        linhas.append("")
        linhas.append("Etapas do pivoteamento (k, linha pivô p, pivô após a troca):")
        # Mostra o sistema após cada etapa da eliminação (coluna k e linha pivô p escolhida)
        for k, linha_pivo, pivo, matriz_etapa, vetor_etapa in etapas:
            linhas.append(f"  k = {k} | p = {linha_pivo} | pivô = {pivo:.8f}")
            linhas.extend("  " + linha for linha in formatar_sistema(matriz_etapa, vetor_etapa))
        linhas.append("")
    return linhas


def secao_precisao_reduzida():
    """Repete os cenários com aritmética de precisão reduzida."""
    linhas = [
        "PRECISÃO REDUZIDA (arredondamento a n algarismos significativos em cada operação)",
        "",
        f"{'Cenário':<20} | {'Algarismos':>10} | {'Erro ingênua (N)':>17} | {'Erro pivoteamento (N)':>22}",
        "-" * 79,
    ]
    # Para cada cenário, compara os métodos com poucos algarismos significativos
    for nome, theta1, theta2 in cenarios_5x5:
        matriz = montar_matriz_5x5(theta1, theta2, angulo_phi)
        vetor_b = produto_matriz_vetor(matriz, forcas_referencia_5x5)
        # Reduz a precisão aos poucos para ver quando a eliminação ingênua começa a errar
        for algarismos in precisoes_reduzidas:
            solucao_ingenua = eliminacao_ingenua(matriz, vetor_b, tolerancia_pivo, algarismos)[0]
            solucao_pivo = eliminacao_pivoteamento_parcial(
                matriz, vetor_b, tolerancia_pivo, algarismos)[0]
            erro_ingenua = norma_infinito([solucao_ingenua[i] - forcas_referencia_5x5[i]
                                           for i in range(5)])
            erro_pivo = norma_infinito([solucao_pivo[i] - forcas_referencia_5x5[i]
                                        for i in range(5)])
            linhas.append(f"{nome:<20} | {algarismos:10d} | {erro_ingenua:17.3e} | {erro_pivo:22.3e}")
    return linhas


def secao_sensibilidade():
    """Investiga o condicionamento do sistema 5x5 com pivoteamento parcial."""
    linhas = [
        f"SENSIBILIDADE DO SISTEMA 5x5 (pivoteamento parcial, perturbação de +{perturbacao} N)",
        "",
        f"{'Cenário':<20} | {'||db||':>8} | {'||dF|| (b2, pedido)':>20} | {'||dF|| (b1, extra)':>19}",
        "-" * 76,
    ]
    # Calcula a sensibilidade (número de condição) da matriz de cada cenário
    for nome, theta1, theta2 in cenarios_5x5:
        matriz = montar_matriz_5x5(theta1, theta2, angulo_phi)
        vetor_b = produto_matriz_vetor(matriz, forcas_referencia_5x5)
        variacao_pedida = variacao_por_perturbacao(matriz, vetor_b, indice_perturbado_pedido,
                                                   perturbacao)
        variacao_extra = variacao_por_perturbacao(matriz, vetor_b, indice_perturbado_extra,
                                                  perturbacao)
        linhas.append(f"{nome:<20} | {perturbacao:8.3f} | {variacao_pedida:20.3e} | {variacao_extra:19.3e}")
    return linhas


def secao_singular():
    """Mostra o que acontece quando theta1 = theta2 (barras sobrepostas)."""
    theta = 15.0
    matriz = montar_matriz_5x5(theta, theta, angulo_phi)
    vetor_b = produto_matriz_vetor(matriz, forcas_referencia_5x5)
    solucao, etapas, _, _ = eliminacao_pivoteamento_parcial(matriz, vetor_b, tolerancia_pivo)

    linhas = [f"CASO LIMITE: theta1 = theta2 = {theta} graus (questão f)", ""]
    # Colunas idênticas tornam a matriz singular: a eliminação para no pivô nulo
    if solucao is None:
        linhas.append("Pivô nulo detectado: as colunas 1 e 2 da matriz são idênticas, a matriz é "
                      "singular e a eliminação foi interrompida.")
    return linhas


def main():
    """Executa todas as partes da atividade e gera o relatório."""
    relatorio = [
        "ATIVIDADE 05b - CONDICIONAMENTO E PIVOTEAMENTO PARCIAL",
        "Estrutura de barras articuladas",
        "",
    ]
    relatorio.extend(secao_parte1())
    relatorio.append("")
    relatorio.extend(secao_cenarios())
    relatorio.extend(secao_precisao_reduzida())
    relatorio.append("")
    relatorio.extend(secao_sensibilidade())
    relatorio.append("")
    relatorio.extend(secao_singular())

    imprimir_e_salvar(relatorio, "resultados_barras.txt")


# Este bloco só executa quando o arquivo é rodado diretamente
# (python main_barras.py).
if __name__ == "__main__":
    main()
