"""
main_reatores.py

Atividade prática 05a - Eliminação Gaussiana Ingênua em uma rede de reatores de
mistura.

O que este script faz:
    1. Monta o sistema linear A*c = b da rede de cinco reatores;
    2. Resolve por eliminação gaussiana ingênua, mostrando a matriz após cada
       pivô;
    3. Calcula o resíduo, conta as operações (FLOPs) e compara com a contagem
       teórica;
    4. Valida a solução (valores do enunciado e balanço global de massa);
    5. Mostra que o método falha quando aparece um pivô nulo;
    6. Imprime tudo no console e salva o mesmo relatório em outputs/resultados_reatores.txt.

O problema físico está em problema_reatores.py e o método em sistemas_lineares.py.

Como executar (dentro da pasta 05_Eliminacao_Gaussiana):
    python main_reatores.py
"""

from problema_reatores import montar_sistema_reatores, balanco_global_massa
from sistemas_lineares import (
    eliminacao_ingenua,
    residuo,
    norma_infinito,
    formatar_sistema,
)
from relatorio import imprimir_e_salvar

# ---------------------------------------------------------------------------
# Configuração (dados de entrada da atividade)
# ---------------------------------------------------------------------------
# Um pivô é considerado nulo se |pivô| <= tolerancia_pivo * (maior |A_ij|)
tolerancia_pivo = 1e-12

# Concentrações esperadas, dadas no enunciado só para conferência [mg/m^3]
concentracoes_enunciado = [11.5094, 11.5094, 19.0566, 16.9983, 11.5094]

# Matriz com pivô inicial nulo, para mostrar a falha do método ingênuo
matriz_pivo_nulo = [[0.0, 1.0],
                    [1.0, 0.0]]
vetor_pivo_nulo = [1.0, 1.0]


def flops_teoricos(n):
    """
    Contagem teórica de operações da eliminação ingênua para um sistema n x n,
    obtida da análise dos laços aninhados.

    Eliminação: para cada coluna há p = n-1-k linhas abaixo do pivô (p vai de
    1 a n-1). Para cada linha: 1 divisão, p multiplicações e p subtrações no laço
    de j, e 1 multiplicação e 1 subtração em b. Somando em p:
        multiplicações e divisões : soma de p*(p+2)
        somas e subtrações        : soma de p*(p+1)
    Substituição retroativa: n divisões, n(n-1)/2 multiplicações e
    n(n-1)/2 subtrações.

    Entrada:
        n : dimensão do sistema

    Saída:
        tupla (multiplicações e divisões, somas e subtrações)
    """
    soma_p = n * (n - 1) // 2                        # soma de p, p = 1..n-1
    soma_p2 = (n - 1) * n * (2 * n - 1) // 6         # soma de p^2, p = 1..n-1
    mult_div = (soma_p2 + 2 * soma_p) + (n + soma_p)
    soma_sub = (soma_p2 + soma_p) + soma_p
    return mult_div, soma_sub


def main():
    """Resolve o sistema dos reatores por eliminação ingênua e gera o relatório."""
    matriz_A, vetor_b = montar_sistema_reatores()
    n = len(vetor_b)

    concentracoes, etapas, mult_div, soma_sub = eliminacao_ingenua(
        matriz_A, vetor_b, tolerancia_pivo)

    relatorio = [
        "ATIVIDADE 05a - ELIMINAÇÃO GAUSSIANA INGÊNUA",
        "Rede de cinco reatores de mistura em regime permanente",
        "",
        "SISTEMA ORIGINAL [A | b]",
        "",
    ]
    relatorio.extend(formatar_sistema(matriz_A, vetor_b))

    relatorio.extend(["", "ELIMINAÇÃO PROGRESSIVA", ""])
    # Mostra o sistema após zerar cada coluna (etapas da eliminação progressiva)
    for k, linha_pivo, pivo, matriz, vetor in etapas:
        relatorio.append(f"Após zerar a coluna {k} (pivô = {pivo:.4f}):")
        relatorio.extend(formatar_sistema(matriz, vetor))
        relatorio.append("")

    # Pivô nulo: a eliminação ingênua falhou; senão, mostra as concentrações e os resíduos
    if concentracoes is None:
        relatorio.append("ERRO: pivô nulo detectado. A eliminação ingênua falhou.")
    else:
        # Resíduo r = A_orig * c - b_orig, calculado com a matriz e o vetor ORIGINAIS
        vetor_residuo = residuo(matriz_A, concentracoes, vetor_b)
        teorico_mult_div, teorico_soma_sub = flops_teoricos(n)
        massa_entrando, massa_saindo = balanco_global_massa(concentracoes)
        maior_diferenca = max(abs(concentracoes[i] - concentracoes_enunciado[i])
                              for i in range(n))

        relatorio.append("CONCENTRAÇÕES CALCULADAS [mg/m^3]")
        relatorio.append("")
        # Compara cada concentração calculada com o valor do enunciado
        for i in range(n):
            relatorio.append(f"c{i + 1} = {concentracoes[i]:.4f}   "
                             f"(enunciado: {concentracoes_enunciado[i]:.4f})")

        relatorio.extend(["", "VERIFICAÇÃO: RESÍDUO r = A_orig * c - b_orig", ""])
        # Resíduo de cada equação: |A c - b| na linha i (deve ser da ordem do arredondamento)
        for i in range(n):
            relatorio.append(f"Resíduo na equação {i + 1}: {abs(vetor_residuo[i]):.2e}")
        relatorio.append(f"Resíduo máximo (norma infinito): {norma_infinito(vetor_residuo):.2e}")

        relatorio.extend(["", "VALIDAÇÃO", ""])
        relatorio.append(f"Maior diferença em relação aos valores do enunciado: {maior_diferenca:.2e} "
                         f"(o enunciado tem 4 casas decimais)")
        relatorio.append(f"Balanço global de massa: entra {massa_entrando:.4f} mg/min | "
                         f"sai {massa_saindo:.4f} mg/min")

        relatorio.extend(["", "CUSTO COMPUTACIONAL (FLOPs, n = 5)", ""])
        relatorio.append(f"{'':<28} | {'Contado':>8} | {'Teórico':>8}")
        relatorio.append("-" * 50)
        relatorio.append(f"{'Multiplicações e divisões':<28} | {mult_div:8d} | {teorico_mult_div:8d}")
        relatorio.append(f"{'Somas e subtrações':<28} | {soma_sub:8d} | {teorico_soma_sub:8d}")
        relatorio.append(f"{'Total de FLOPs':<28} | {mult_div + soma_sub:8d} | "
                         f"{teorico_mult_div + teorico_soma_sub:8d}")

    # Demonstração da limitação do método ingênuo (questão j)
    solucao_falha, _, _, _ = eliminacao_ingenua(matriz_pivo_nulo, vetor_pivo_nulo, tolerancia_pivo)
    relatorio.extend(["", "LIMITAÇÃO: PIVÔ NULO (questão j)", ""])
    relatorio.extend(formatar_sistema(matriz_pivo_nulo, vetor_pivo_nulo))
    # Sistema reordenado com zero na posição do pivô: a eliminação ingênua não consegue começar
    if solucao_falha is None:
        relatorio.append("Pivô nulo detectado na coluna 1: a eliminação ingênua foi interrompida.")

    imprimir_e_salvar(relatorio, "resultados_reatores.txt")


# Este bloco só executa quando o arquivo é rodado diretamente
# (python main_reatores.py).
if __name__ == "__main__":
    main()
