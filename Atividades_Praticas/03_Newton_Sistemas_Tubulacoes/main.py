"""
main.py

Atividade prática 03 - Método de Newton-Raphson para sistemas não lineares
aplicado à divisão de vazão em dois ramos de tubulação em paralelo.

O que este script faz:
    1. Calcula os coeficientes de resistência hidráulica R1 e R2;
    2. Resolve o sistema F1 = 0 (conservação da vazão) e F2 = 0 (igualdade das
       perdas de carga) pelo método de Newton-Raphson, com a regra de Cramer;
    3. Verifica a solução fisicamente e compara com a solução analítica;
    4. Repete a solução com outras estimativas iniciais (questão f);
    5. Imprime tudo no console e salva o mesmo relatório em
       outputs/resultados.txt.

O problema físico está em problema_tubulacoes.py e o método em
metodos_sistemas.py.

Como executar (dentro da pasta 03_Newton_Sistemas_Tubulacoes):
    python main.py
"""

import os  # biblioteca padrão do Python, usada só para montar o caminho da pasta outputs

from problema_tubulacoes import (
    funcoes_sistema,
    jacobiana_sistema,
    resistencia_ramo1,
    resistencia_ramo2,
    vazao_total,
    diametro_ramo1,
    diametro_ramo2,
    velocidade_media,
    perda_de_carga,
    vazoes_analiticas,
)
from metodos_sistemas import newton_raphson_sistema_2x2

# ---------------------------------------------------------------------------
# Configuração do método (dados de entrada da atividade)
# ---------------------------------------------------------------------------
chute_inicial_ramo1 = 0.030   # Q1 inicial [m^3/s]
chute_inicial_ramo2 = 0.020   # Q2 inicial [m^3/s]
tolerancia = 1e-8             # critério de parada: max(|dQ1|, |dQ2|) < tolerancia [m^3/s]

# Número máximo de iterações, para evitar laço infinito caso o método não convirja.
max_iteracoes = 50

# Outras estimativas iniciais (Q1, Q2) [m^3/s], para a questão (f) do enunciado.
# A última tem vazão negativa no ramo 2, de propósito: mostra que o método
# pode convergir para a solução sem sentido físico.
chutes_alternativos = [
    (0.040, 0.010),
    (0.010, 0.040),
    (0.025, 0.025),
    (0.200, 0.100),
    (0.010, -0.020),
]


def formatar_tabela_iteracoes(historico):
    """
    Converte o histórico do método em linhas de texto alinhadas em colunas.

    Entrada:
        historico : lista de tuplas devolvida por newton_raphson_sistema_2x2()

    Saída:
        lista de strings (cabeçalho, separador e uma linha por iteração)
    """
    cabecalho = (f"{'k':>3} | {'Q1':>10} | {'Q2':>10} | {'F1':>11} | {'F2':>11} | "
                 f"{'dQ1':>11} | {'dQ2':>11}")
    linhas = [cabecalho, "-" * len(cabecalho)]

    # Uma linha da tabela por iteração registrada no histórico
    for k, vazao1, vazao2, f1, f2, correcao1, correcao2 in historico:
        linhas.append(f"{k:3d} | {vazao1:10.6f} | {vazao2:10.6f} | {f1:11.3e} | "
                      f"{f2:11.3e} | {correcao1:11.3e} | {correcao2:11.3e}")

    return linhas


def classificar_solucao(vazao_ramo1, vazao_ramo2, convergiu):
    """
    Diz se a solução encontrada faz sentido físico.

    Entradas:
        vazao_ramo1, vazao_ramo2 : vazões encontradas [m^3/s]
        convergiu                : True se o método convergiu

    Saída:
        texto: "sim", "não (vazão negativa)" ou "não convergiu"
    """
    # Sem convergência não há solução para classificar
    if not convergiu:
        return "não convergiu"
    # Fisicamente válida só se a água escoa no sentido previsto nos dois ramos (vazões positivas)
    if vazao_ramo1 > 0 and vazao_ramo2 > 0:
        return "sim"
    return "não (vazão negativa)"


def montar_secao_resultados(vazao_ramo1, vazao_ramo2, n_iteracoes):
    """
    Monta as linhas com os resultados, a verificação física e a validação.

    Entradas:
        vazao_ramo1, vazao_ramo2 : vazões convergidas [m^3/s]
        n_iteracoes              : total de iterações realizadas

    Saída:
        lista de strings
    """
    velocidade1 = velocidade_media(vazao_ramo1, diametro_ramo1)
    velocidade2 = velocidade_media(vazao_ramo2, diametro_ramo2)
    perda1 = perda_de_carga(resistencia_ramo1, vazao_ramo1)
    perda2 = perda_de_carga(resistencia_ramo2, vazao_ramo2)

    # Solução em forma fechada, usada como referência para validar o método
    vazao1_analitica, vazao2_analitica = vazoes_analiticas()
    maior_diferenca = max(abs(vazao_ramo1 - vazao1_analitica),
                          abs(vazao_ramo2 - vazao2_analitica))

    return [
        f"Convergência atingida em {n_iteracoes} iterações",
        f"Vazão no ramo 1: Q1 = {vazao_ramo1:.6f} m^3/s",
        f"Vazão no ramo 2: Q2 = {vazao_ramo2:.6f} m^3/s",
        f"Velocidades médias: U1 = {velocidade1:.4f} m/s | U2 = {velocidade2:.4f} m/s",
        "",
        "VERIFICAÇÃO FÍSICA",
        f"Conservação da vazão: Q1 + Q2 = {vazao_ramo1 + vazao_ramo2:.6f} m^3/s "
        f"(vazão total Q = {vazao_total:.6f} m^3/s)",
        f"Perda de carga no ramo 1: hL1 = {perda1:.6f} m",
        f"Perda de carga no ramo 2: hL2 = {perda2:.6f} m",
        "",
        "VALIDAÇÃO COM A SOLUÇÃO ANALÍTICA (Q1/Q2 = sqrt(R2/R1))",
        f"Q1 analítica = {vazao1_analitica:.6f} m^3/s | Q2 analítica = {vazao2_analitica:.6f} m^3/s",
        f"Maior diferença em relação à solução numérica: {maior_diferenca:.2e} m^3/s",
    ]


def formatar_teste_estimativas():
    """
    Resolve o sistema com cada estimativa inicial de chutes_alternativos e
    resume os resultados em uma tabela.

    Saída:
        lista de strings (cabeçalho, separador e uma linha por estimativa)
    """
    cabecalho = (f"{'Q1 inicial':>10} | {'Q2 inicial':>10} | {'Iterações':>9} | "
                 f"{'Q1 final':>10} | {'Q2 final':>10} | Solução física?")
    linhas = [cabecalho, "-" * len(cabecalho)]

    # Testa cada par de chutes alternativos para ver se Newton chega à mesma solução
    for chute_ramo1, chute_ramo2 in chutes_alternativos:
        vazao1, vazao2, historico, convergiu = newton_raphson_sistema_2x2(
            funcoes_sistema, jacobiana_sistema, chute_ramo1, chute_ramo2,
            tolerancia, max_iteracoes)
        linhas.append(f"{chute_ramo1:10.3f} | {chute_ramo2:10.3f} | {len(historico):9d} | "
                      f"{vazao1:10.6f} | {vazao2:10.6f} | "
                      f"{classificar_solucao(vazao1, vazao2, convergiu)}")

    return linhas


def main():
    """Resolve o problema das tubulações e gera o relatório."""
    vazao1, vazao2, historico, convergiu = newton_raphson_sistema_2x2(
        funcoes_sistema,
        jacobiana_sistema,
        chute_inicial_ramo1,
        chute_inicial_ramo2,
        tolerancia,
        max_iteracoes,
    )

    # Monta o relatório como lista de linhas (assim o mesmo texto é impresso
    # no console e salvo em arquivo, sem repetir código)
    relatorio = [
        "ATIVIDADE 03 - NEWTON-RAPHSON PARA SISTEMAS NÃO LINEARES",
        "Divisão de vazão em dois ramos de tubulação em paralelo",
        "",
        "COEFICIENTES DE RESISTÊNCIA HIDRÁULICA (hL = R * Q^2)",
        f"R1 = {resistencia_ramo1:.4f} s^2/m^5 | R2 = {resistencia_ramo2:.4f} s^2/m^5",
        "",
        f"Estimativa inicial: Q1 = {chute_inicial_ramo1:.6f} m^3/s | "
        f"Q2 = {chute_inicial_ramo2:.6f} m^3/s",
        f"Critério de parada: max(|dQ1|, |dQ2|) < {tolerancia:.0e} m^3/s",
        "",
    ]

    relatorio.extend(formatar_tabela_iteracoes(historico))
    relatorio.append("Q1, Q2, F1 e F2: valores no início de cada iteração (F1 em m^3/s, F2 em m); "
                     "dQ1 e dQ2: correções calculadas.")
    relatorio.append("")

    # Convergiu: reporta vazões e perdas; senão, avisa que o método parou pelo limite
    if convergiu:
        relatorio.extend(montar_secao_resultados(vazao1, vazao2, len(historico)))
    else:
        relatorio.append(f"ATENÇÃO: o método não convergiu (máximo de {max_iteracoes} "
                         f"iterações ou Jacobiana singular).")

    relatorio.append("")
    relatorio.append("OUTRAS ESTIMATIVAS INICIAIS (questão f)")
    relatorio.append("")
    relatorio.extend(formatar_teste_estimativas())

    texto_relatorio = "\n".join(relatorio)
    print(texto_relatorio)

    # Salva o relatório em outputs/, ao lado deste script, não importa de
    # qual pasta o programa foi executado
    pasta_do_script = os.path.dirname(os.path.abspath(__file__))
    pasta_de_saida = os.path.join(pasta_do_script, "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)  # cria a pasta se ela não existir
    caminho_do_arquivo = os.path.join(pasta_de_saida, "resultados.txt")
    with open(caminho_do_arquivo, "w", encoding="utf-8") as arquivo:
        arquivo.write(texto_relatorio + "\n")


# Este bloco só executa quando o arquivo é rodado diretamente
# (python main.py). Se outro arquivo importar este módulo, por exemplo o
# graficos.py para reaproveitar a configuração, o main() não roda sozinho.
if __name__ == "__main__":
    main()
