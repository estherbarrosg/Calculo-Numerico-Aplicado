"""
main.py

Atividade prática 06 - Inversão Matricial por Decomposição LU, aplicada à
flexibilidade de uma estrutura de molas.

O que este script faz:
    1. Parte 1: inverte a matriz de rigidez 2x2 por LU e compara com o resultado
       analítico (cálculo "no papel");
    2. Parte 2: monta K (5x5), faz UMA decomposição K = LU, calcula C = K^-1
       coluna a coluna e verifica K*C = I e a simetria de C;
    3. Calcula os deslocamentos u = C*F para o carregamento proposto;
    4. Demonstra as questões (f) mola pouco rígida e (g) estrutura sem restrições;
    5. Imprime tudo no console e salva o mesmo relatório em outputs/resultados.txt.

O problema físico está em problema_molas.py e o método em decomposicao_lu.py.

Como executar (dentro da pasta 06_Inversao_Matricial_LU):
    python main.py
"""

import os  # biblioteca padrão do Python, usada só para montar o caminho da pasta outputs

from problema_molas import (
    constantes_molas_2gdl,
    constantes_molas_5gdl,
    carregamento,
    montar_matriz_rigidez,
)
from decomposicao_lu import (
    inversa_por_lu,
    produto_matrizes,
    produto_matriz_vetor,
    erro_maximo_entre,
    identidade,
)

# ---------------------------------------------------------------------------
# Configuração (dados de entrada da atividade)
# ---------------------------------------------------------------------------
# Um pivô é considerado nulo se |pivô| <= tolerancia_pivo * (maior |K_ij|)
tolerancia_pivo = 1e-12

indice_mola_macia = 3     # mola k3 (a partir de 0), reduzida na questão (f)
fator_mola_macia = 0.01   # a mola fica com 1% da rigidez original


def formatar_matriz(matriz, formato):
    """
    Converte uma matriz em linhas de texto.

    Entradas:
        matriz  : lista de listas
        formato : formato de cada elemento, por exemplo "{:9.1f}"

    Saída:
        lista de strings (uma por linha da matriz)
    """
    return ["[" + " ".join(formato.format(valor) for valor in linha) + "]"
            for linha in matriz]


def erro_simetria(matriz):
    """
    Maior diferença |C_ij - C_ji| (zero para uma matriz perfeitamente simétrica).

    Entrada:
        matriz : lista de listas n x n

    Saída:
        max |C_ij - C_ji|
    """
    n = len(matriz)
    return max(abs(matriz[i][j] - matriz[j][i]) for i in range(n) for j in range(n))


def secao_parte1():
    """Parte 1: sistema com 2 graus de liberdade, comparado com o cálculo analítico."""
    k0, k1, k2 = constantes_molas_2gdl
    matriz_k = montar_matriz_rigidez(constantes_molas_2gdl)
    matriz_c, _, _ = inversa_por_lu(matriz_k, tolerancia_pivo)

    # Inversa analítica de uma 2x2 simétrica [[a, b], [b, d]]:
    # (1/det) * [[d, -b], [-b, a]], com det = a*d - b^2
    a, b, d = k0 + k1, -k1, k1 + k2
    determinante = a * d - b * b
    inversa_analitica = [[d / determinante, -b / determinante],
                         [-b / determinante, a / determinante]]

    linhas = [
        f"PARTE 1 - SISTEMA COM 2 GRAUS DE LIBERDADE (k0 = {k0:.0f}, k1 = {k1:.0f}, k2 = {k2:.0f} N/m)",
        "",
        "Matriz de rigidez K [N/m]:",
    ]
    linhas.extend(formatar_matriz(matriz_k, "{:9.1f}"))
    linhas.append("")
    linhas.append("Matriz de flexibilidade C = K^-1 por decomposição LU [m/N]:")
    linhas.extend(formatar_matriz(matriz_c, "{:12.4e}"))
    linhas.append("")
    linhas.append("Matriz C analítica (1/det * [[k1+k2, k1], [k1, k0+k1]]) [m/N]:")
    linhas.extend(formatar_matriz(inversa_analitica, "{:12.4e}"))
    linhas.append("")
    linhas.append(f"Diferença entre LU e analítica: {erro_maximo_entre(matriz_c, inversa_analitica):.2e}")
    linhas.append(f"Erro de K*C em relação à identidade: "
                  f"{erro_maximo_entre(produto_matrizes(matriz_k, matriz_c), identidade(2)):.2e}")
    linhas.append(f"Simetria: C12 = {matriz_c[0][1]:.4e} | C21 = {matriz_c[1][0]:.4e}")
    return linhas


def secao_parte2():
    """Parte 2: sistema com 5 graus de liberdade."""
    matriz_k = montar_matriz_rigidez(constantes_molas_5gdl)
    n = len(matriz_k)
    matriz_c, matriz_l, matriz_u = inversa_por_lu(matriz_k, tolerancia_pivo)

    deslocamentos = produto_matriz_vetor(matriz_c, carregamento)

    # Verificação do carregamento: K*u deve reproduzir o vetor de forças F
    forcas_recalculadas = produto_matriz_vetor(matriz_k, deslocamentos)
    residuo_forcas = max(abs(forcas_recalculadas[i] - carregamento[i]) for i in range(n))

    linhas = [
        "PARTE 2 - SISTEMA COM 5 GRAUS DE LIBERDADE",
        "",
        "Matriz de rigidez K [N/m]:",
    ]
    linhas.extend(formatar_matriz(matriz_k, "{:9.1f}"))
    linhas.extend(["", "Matriz L (triangular inferior, diagonal 1):"])
    linhas.extend(formatar_matriz(matriz_l, "{:9.4f}"))
    linhas.extend(["", "Matriz U (triangular superior):"])
    linhas.extend(formatar_matriz(matriz_u, "{:9.1f}"))
    linhas.append("")
    linhas.append(f"Verificação da decomposição: erro máximo de L*U em relação a K = "
                  f"{erro_maximo_entre(produto_matrizes(matriz_l, matriz_u), matriz_k):.2e}")
    linhas.extend(["", "Matriz de flexibilidade C = K^-1 [m/N]:"])
    linhas.extend(formatar_matriz(matriz_c, "{:11.4e}"))
    linhas.extend(["", "VERIFICAÇÕES"])
    linhas.append(f"Erro máximo de K*C em relação à identidade: "
                  f"{erro_maximo_entre(produto_matrizes(matriz_k, matriz_c), identidade(n)):.2e}")
    linhas.append(f"Erro máximo de simetria de C: {erro_simetria(matriz_c):.2e}")
    linhas.extend(["", "DESLOCAMENTOS u = C*F PARA F = "
                       + str([f"{valor:.0f}" for valor in carregamento]).replace("'", "") + " N"])
    # Um deslocamento por nó, em metros e em milímetros
    for i in range(n):
        linhas.append(f"u{i + 1} = {deslocamentos[i]:10.6f} m ({deslocamentos[i] * 1000:8.3f} mm)")
    linhas.append(f"Verificação: erro máximo de K*u em relação a F = {residuo_forcas:.2e} N")
    return linhas


def secao_mola_macia():
    """Questão (f): efeito de uma mola muito pouco rígida na matriz de flexibilidade."""
    constantes_macias = constantes_molas_5gdl[:]
    constantes_macias[indice_mola_macia] = constantes_molas_5gdl[indice_mola_macia] * fator_mola_macia

    c_original, _, _ = inversa_por_lu(montar_matriz_rigidez(constantes_molas_5gdl), tolerancia_pivo)
    c_macia, _, _ = inversa_por_lu(montar_matriz_rigidez(constantes_macias), tolerancia_pivo)

    linhas = [
        f"QUESTÃO (f): MOLA k{indice_mola_macia} REDUZIDA DE "
        f"{constantes_molas_5gdl[indice_mola_macia]:.0f} PARA {constantes_macias[indice_mola_macia]:.0f} N/m",
        "",
        f"{'Elemento':<10} | {'C original (m/N)':>17} | {'C com mola macia (m/N)':>23} | {'Razão':>8}",
        "-" * 68,
    ]
    # Compara a flexibilidade de cada nó (diagonal de C) antes e depois de amolecer a mola
    for i in range(len(c_original)):
        linhas.append(f"C{i + 1}{i + 1:<8} | {c_original[i][i]:17.4e} | "
                      f"{c_macia[i][i]:23.4e} | {c_macia[i][i] / c_original[i][i]:8.2f}")
    return linhas


def secao_sem_restricoes():
    """Questão (g): estrutura sem restrições nas extremidades (k0 = k5 = 0)."""
    constantes_livres = constantes_molas_5gdl[:]
    constantes_livres[0] = 0.0
    constantes_livres[-1] = 0.0
    matriz_livre = montar_matriz_rigidez(constantes_livres)
    matriz_c, _, _ = inversa_por_lu(matriz_livre, tolerancia_pivo)

    linhas = ["QUESTÃO (g): ESTRUTURA SEM RESTRIÇÕES NAS EXTREMIDADES (k0 = k5 = 0)", "",
              "Matriz de rigidez K [N/m]:"]
    linhas.extend(formatar_matriz(matriz_livre, "{:9.1f}"))
    linhas.append("")
    # Sem apoios, K é singular: a decomposição LU encontra pivô nulo e não há inversa
    if matriz_c is None:
        linhas.append("Pivô nulo detectado na decomposição LU: K é singular (soma de cada linha "
                      "igual a zero) e não pode ser invertida.")
    return linhas


def main():
    """Executa as partes da atividade e gera o relatório."""
    relatorio = [
        "ATIVIDADE 06 - INVERSÃO MATRICIAL POR DECOMPOSIÇÃO LU",
        "Flexibilidade de uma estrutura de molas",
        "",
    ]
    # Monta o relatório juntando as seções na ordem do enunciado
    for secao in (secao_parte1, secao_parte2, secao_mola_macia, secao_sem_restricoes):
        relatorio.extend(secao())
        relatorio.append("")

    texto_relatorio = "\n".join(relatorio)
    print(texto_relatorio)

    # Salva o relatório em outputs/, ao lado deste script, não importa de
    # qual pasta o programa foi executado
    pasta_do_script = os.path.dirname(os.path.abspath(__file__))
    pasta_de_saida = os.path.join(pasta_do_script, "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)  # cria a pasta se ela não existir
    with open(os.path.join(pasta_de_saida, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto_relatorio + "\n")


# Este bloco só executa quando o arquivo é rodado diretamente
# (python main.py). Se outro arquivo importar este módulo, por exemplo o
# graficos.py para reaproveitar a configuração, o main() não roda sozinho.
if __name__ == "__main__":
    main()
