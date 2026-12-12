"""
main.py

PPC1 - Sedimentação de uma esfera em baixo Reynolds, resolvida com Runge-Kutta
de quarta ordem (RK4) implementado do zero.

O que este script faz (os números são os itens do enunciado do PPC):
    1. Re -> 0: compara RK4 com a solução analítica de Stokes para vários St;
    2. Varia o passo h: ordem de convergência (St = 1) e limite de estabilidade
       (St pequeno, em que h/St grande faz o RK4 divergir);
    3. Re diferente de 0: resolve a equação com o termo de Oseen;
    4. Valida a solução numérica com a solução analítica de Riccati (e confere
       a própria solução analítica, resíduo na EDO);
    5. Compara vários Re_s com o limite Re -> 0 (desvio em relação a Stokes);
    6. Imprime tudo no console e salva o relatório em outputs/resultados.txt e
       os dados da velocidade em outputs/dados_velocidade.txt.

O problema físico está em problema_esfera.py e o método em metodo_runge_kutta.py.

Como executar (dentro da pasta PPC_01_Sedimentacao_Esfera_RK4):
    python main.py
"""

import math  # log2 (ordem de convergência) e log (tempo de relaxação)
import os    # só para montar o caminho da pasta outputs

from problema_esfera import (
    derivada_velocidade,
    velocidade_analitica_stokes,
    velocidade_analitica_oseen,
    velocidade_terminal_oseen,
)
from metodo_runge_kutta import integrar_rk4

# ---------------------------------------------------------------------------
# Configuração do estudo (todas as grandezas são adimensionais)
# ---------------------------------------------------------------------------
velocidade_inicial = 0.0          # a esfera parte do repouso: v*(0) = 0
tempo_final = 20.0                # t* final dos estudos de comparação
passo_base = 0.01                 # h usado nas análises 1, 3, 4 e 5

# Item 1: números de Stokes comparados (Re = 0)
numeros_stokes = [0.05, 0.1, 0.5, 1.0, 2.0, 5.0]

# Item 2a: refinamento do passo. Potências de 2 dividem o intervalo sem erro de
# arredondamento. Com St = 1, h/St varia de 1 a 1/128.
stokes_refinamento = 1.0
tempo_final_refinamento = 8.0
passos_refinamento = [1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125]
reynolds_refinamento = 1.0        # mesmo refinamento repetido com termo de Oseen

# Item 2b: estabilidade. A EDO de Stokes é y' = -y/St, e o RK4 só é estável se
# h/St < 2,785. Com St = 0,1 isso dá h < 0,2785.
stokes_estabilidade = 0.1
tempo_final_estabilidade = 3.0
passos_estabilidade = [0.05, 0.1, 0.2, 0.25, 0.3, 0.5]

# Itens 3 e 4: Reynolds com efeito inercial (Oseen vale para Re_s menor que ~1)
stokes_oseen = 1.0
reynolds_oseen = [0.1, 0.5, 1.0]
stokes_varridos_oseen = [0.1, 1.0, 5.0]   # validação para outros St, com Re = 1
tempos_amostra = [0.5, 1.0, 2.0, 5.0, 10.0, 20.0]   # t* em que v* é impressa

# Item 5: Reynolds comparados com o limite assintótico
reynolds_comparacao = [0.0, 0.1, 0.25, 0.5, 1.0]
fracao_terminal = 0.99            # define o tempo de relaxação (99 % de v_inf)
instantes_desvio = [0.5, 2.0, 5.0]   # t* em que o desvio relativo a Stokes é tabelado
epsilon_residuo = 1e-6            # passo da derivada numérica que confere a solução analítica


def resolver_caso(stokes, reynolds, passo, tempo_total):
    """
    Integra St * dv*/dt* = 1 - v* - (3/8) * Re_s * v*^2 com RK4, de t* = 0 a tempo_total.

    Saída:
        lista_tempos, lista_velocidades (uma posição por instante)
    """
    # integrar_rk4 espera uma função só de (t, v). A lambda fixa St e Re_s.
    funcao = lambda tempo, velocidade: derivada_velocidade(tempo, velocidade, stokes, reynolds)
    return integrar_rk4(funcao, velocidade_inicial, 0.0, tempo_total, passo)


def solucao_exata(tempo, stokes, reynolds):
    """Solução analítica: Stokes se Re_s = 0, senão Riccati (que também cobre Re_s = 0)."""
    return velocidade_analitica_oseen(tempo, stokes, reynolds)


def erro_maximo(lista_tempos, lista_velocidades, stokes, reynolds):
    """Maior |v_numérica - v_exata| entre todos os instantes da simulação."""
    maior_erro = 0.0
    # Compara cada ponto da trajetória numérica com a solução exata
    for tempo, velocidade in zip(lista_tempos, lista_velocidades):
        erro = abs(velocidade - solucao_exata(tempo, stokes, reynolds))
        # Guarda o maior erro encontrado até agora
        if erro > maior_erro:
            maior_erro = erro
    return maior_erro


def ordens_observadas(passos, erros):
    """
    Ordem observada entre refinamentos sucessivos: p = log2( e(h) / e(h/2) ).
    Cada passo é a metade do anterior, então a lista tem um elemento a menos.
    """
    return [math.log2(erros[i] / erros[i + 1]) for i in range(len(erros) - 1)]


def tempo_de_relaxacao(lista_tempos, lista_velocidades, velocidade_terminal):
    """Primeiro instante em que v* alcança fracao_terminal * v_inf."""
    # Percorre a trajetória até a velocidade atingir a fração pedida da velocidade terminal
    for tempo, velocidade in zip(lista_tempos, lista_velocidades):
        # Primeiro instante em que a fração foi atingida
        if velocidade >= fracao_terminal * velocidade_terminal:
            return tempo
    return float("nan")   # não alcançou dentro do tempo simulado


# ---------------------------------------------------------------------------
# Análises. Cada uma devolve linhas de texto para o relatório.
# ---------------------------------------------------------------------------
def analise_stokes():
    """Item 1: RK4 x solução de Stokes (Re = 0) para vários St."""
    linhas = ["", "=" * 78,
              f"ITEM 1 - Re -> 0: RK4 x solução analítica de Stokes (h = {passo_base}, t* = 0 a {tempo_final:g})",
              "=" * 78,
              f"{'St':>6} | {'v*(t*=St) RK4':>14} | {'1 - 1/e':>10} | {'erro máx |RK4 - exata|':>24}",
              "-" * 78]
    # Resolve o caso de Stokes (Re = 0) para cada número de Stokes
    for stokes in numeros_stokes:
        tempos, velocidades = resolver_caso(stokes, 0.0, passo_base, tempo_final)
        # v* em t* = St é 1 - exp(-1); o valor numérico é o do instante mais próximo
        indice = round(stokes / passo_base)
        linhas.append(f"{stokes:>6g} | {velocidades[indice]:>14.8f} | {1.0 - math.exp(-1.0):>10.8f} | "
                      f"{erro_maximo(tempos, velocidades, stokes, 0.0):>24.3e}")
    return linhas


def analise_refinamento(stokes, reynolds, rotulo):
    """Item 2a: erro máximo e ordem observada ao refinar o passo."""
    linhas = ["", f"{rotulo}: St = {stokes:g}, Re_s = {reynolds:g}, t* = 0 a {tempo_final_refinamento:g}",
              f"{'h':>10} | {'h/St':>8} | {'erro máx':>12} | {'ordem observada':>16}",
              "-" * 56]
    erros = []
    # Erro máximo para cada passo h (refinamento)
    for passo in passos_refinamento:
        tempos, velocidades = resolver_caso(stokes, reynolds, passo, tempo_final_refinamento)
        erros.append(erro_maximo(tempos, velocidades, stokes, reynolds))
    ordens = ordens_observadas(passos_refinamento, erros)
    # Uma linha por passo; a ordem observada compara o erro com o do passo anterior
    for i, passo in enumerate(passos_refinamento):
        ordem = f"{ordens[i - 1]:>16.2f}" if i > 0 else f"{'-':>16}"
        linhas.append(f"{passo:>10.6f} | {passo / stokes:>8.4f} | {erros[i]:>12.3e} | {ordem}")
    return linhas


def analise_estabilidade():
    """Item 2b: para St pequeno, h/St grande faz o RK4 divergir."""
    linhas = ["", f"ESTABILIDADE: St = {stokes_estabilidade:g}, Re_s = 0, t* = 0 a {tempo_final_estabilidade:g} "
                  "(limite teórico do RK4: h/St < 2,785)",
              f"{'h':>8} | {'h/St':>6} | {'v*(tf) RK4':>14} | {'v*(tf) exata':>13} | {'erro máx':>12} | situação",
              "-" * 78]
    exata_final = solucao_exata(tempo_final_estabilidade, stokes_estabilidade, 0.0)
    # Roda passos cada vez maiores para achar o limite de estabilidade do RK4
    for passo in passos_estabilidade:
        tempos, velocidades = resolver_caso(stokes_estabilidade, 0.0, passo, tempo_final_estabilidade)
        razao = passo / stokes_estabilidade
        situacao = "estável" if razao < 2.785 else "INSTÁVEL (diverge)"
        linhas.append(f"{passo:>8.3f} | {razao:>6.2f} | {velocidades[-1]:>14.6e} | {exata_final:>13.8f} | "
                      f"{erro_maximo(tempos, velocidades, stokes_estabilidade, 0.0):>12.3e} | {situacao}")
    return linhas


def analise_oseen():
    """Itens 3 e 4: Re_s diferente de 0, comparado com a solução de Riccati."""
    linhas = ["", "=" * 78,
              f"ITENS 3 e 4 - Re_s diferente de 0 (Oseen): RK4 x Riccati (St = {stokes_oseen:g}, h = {passo_base})",
              "=" * 78,
              f"{'Re_s':>6} | {'v_inf (eq. 11)':>14} | {'v*(tf) RK4':>12} | {'erro máx |RK4 - Riccati|':>25}",
              "-" * 78]
    # Velocidade terminal de Oseen comparada com a numérica, para cada Reynolds
    for reynolds in reynolds_oseen:
        tempos, velocidades = resolver_caso(stokes_oseen, reynolds, passo_base, tempo_final)
        linhas.append(f"{reynolds:>6g} | {velocidade_terminal_oseen(reynolds):>14.8f} | "
                      f"{velocidades[-1]:>12.8f} | {erro_maximo(tempos, velocidades, stokes_oseen, reynolds):>25.3e}")

    linhas += ["", f"Velocidade v*(t*) em instantes selecionados (St = {stokes_oseen:g}); cada célula: RK4 / Riccati",
               f"{'Re_s':>6} | " + " | ".join(f"{'t*=' + format(t, 'g'):>19}" for t in tempos_amostra),
               "-" * 78]
    # Para cada Reynolds, compara RK4 e solução exata em alguns instantes
    for reynolds in reynolds_oseen:
        tempos, velocidades = resolver_caso(stokes_oseen, reynolds, passo_base, tempo_final)
        celulas = []
        # Um par (numérico/exato) por instante amostrado
        for tempo in tempos_amostra:
            indice = round(tempo / passo_base)
            celulas.append(f"{velocidades[indice]:.6f}/{solucao_exata(tempo, stokes_oseen, reynolds):.6f}")
        linhas.append(f"{reynolds:>6g} | " + " | ".join(f"{celula:>19}" for celula in celulas))

    linhas += ["", f"Validação para outros St (Re_s = 1, h = {passo_base}):",
               f"{'St':>6} | {'erro máx |RK4 - Riccati|':>25}", "-" * 36]
    # Erro máximo do RK4 para vários números de Stokes, com Re = 1
    for stokes in stokes_varridos_oseen:
        tempos, velocidades = resolver_caso(stokes, 1.0, passo_base, tempo_final)
        linhas.append(f"{stokes:>6g} | {erro_maximo(tempos, velocidades, stokes, 1.0):>25.3e}")
    return linhas


def analise_solucao_analitica():
    """
    Confere a própria solução analítica de Riccati, de forma independente do
    RK4: calcula dv/dt por diferença central e compara com o lado direito da EDO.
    """
    linhas = ["", "Conferência da solução analítica: resíduo |dv/dt (dif. central) - f(t, v)|",
              f"{'St':>6} | {'Re_s':>6} | {'resíduo máx (t* = 0,1 a 5)':>28}", "-" * 46]
    instantes = [0.1, 0.5, 1.0, 2.0, 5.0]
    # Confere a solução analítica (Riccati) em vários casos (St, Re)
    for stokes, reynolds in [(1.0, 0.1), (1.0, 1.0), (0.1, 0.5), (2.0, 0.3)]:
        residuo_maximo = 0.0
        # Derivada por diferença central; o resíduo mede o quanto ela deixa de satisfazer a EDO
        for tempo in instantes:
            derivada_numerica = (solucao_exata(tempo + epsilon_residuo, stokes, reynolds)
                                 - solucao_exata(tempo - epsilon_residuo, stokes, reynolds)) / (2.0 * epsilon_residuo)
            derivada_edo = derivada_velocidade(tempo, solucao_exata(tempo, stokes, reynolds), stokes, reynolds)
            residuo_maximo = max(residuo_maximo, abs(derivada_numerica - derivada_edo))
        linhas.append(f"{stokes:>6g} | {reynolds:>6g} | {residuo_maximo:>28.3e}")
    limite_reynolds_nulo = abs(solucao_exata(1.3, 0.7, 1e-12) - velocidade_analitica_stokes(1.3, 0.7))
    linhas.append(f"Limite Re_s -> 0 (1e-12): |Riccati - Stokes| em t* = 1,3, St = 0,7: {limite_reynolds_nulo:.3e}")
    return linhas


def analise_desvio():
    """Item 5: desvio de cada Re_s em relação ao limite Re -> 0 (Stokes)."""
    linhas = ["", "=" * 78,
              f"ITEM 5 - Desvio em relação a Re -> 0 (St = {stokes_oseen:g}, h = {passo_base}, t* = 0 a {tempo_final:g})",
              "=" * 78,
              f"{'Re_s':>6} | {'v_inf':>8} | {'queda de v_inf':>14} | {'t* de 99% v_inf':>15} | "
              + " | ".join(f"{'desvio em t*=' + format(t, 'g'):>17}" for t in instantes_desvio),
              "-" * 98]
    _, velocidades_stokes = resolver_caso(stokes_oseen, 0.0, passo_base, tempo_final)
    # Desvio percentual em relação ao caso de Stokes, para cada Reynolds
    for reynolds in reynolds_comparacao:
        tempos, velocidades = resolver_caso(stokes_oseen, reynolds, passo_base, tempo_final)
        velocidade_terminal = velocidade_terminal_oseen(reynolds)
        # desvio relativo (v - v_Stokes) / v_Stokes, em %, nos instantes escolhidos
        desvios = []
        # Desvio em cada instante amostrado
        for tempo in instantes_desvio:
            indice = round(tempo / passo_base)
            desvios.append(100.0 * (velocidades[indice] - velocidades_stokes[indice]) / velocidades_stokes[indice])
        linhas.append(f"{reynolds:>6g} | {velocidade_terminal:>8.5f} | "
                      f"{100.0 * (1.0 - velocidade_terminal):>13.2f}% | "
                      f"{tempo_de_relaxacao(tempos, velocidades, velocidade_terminal):>15.2f} | "
                      + " | ".join(f"{desvio:>16.2f}%" for desvio in desvios))
    return linhas


def salvar_dados(pasta_de_saida):
    """
    Salva em colunas (t*, v* para cada Re_s) a evolução da velocidade com St = 1,
    a cada 0,5 unidade de tempo. É o arquivo de dados que a APC1 previa.
    """
    casos = [resolver_caso(stokes_oseen, reynolds, passo_base, tempo_final)[1]
             for reynolds in reynolds_comparacao]
    intervalo = round(0.5 / passo_base)   # posições da lista entre duas linhas gravadas
    caminho = os.path.join(pasta_de_saida, "dados_velocidade.txt")
    with open(caminho, "w", encoding="utf-8") as arquivo:
        arquivo.write(f"# v*(t*) por RK4, St = {stokes_oseen:g}, h = {passo_base}\n")
        arquivo.write("# colunas: t*  e  v* para cada Re_s: " +
                      ", ".join(f"{r:g}" for r in reynolds_comparacao) + "\n")
        # Grava uma linha a cada "intervalo" passos, com a velocidade de todos os casos
        for indice in range(0, len(casos[0]), intervalo):
            colunas = "  ".join(f"{caso[indice]:.8f}" for caso in casos)
            arquivo.write(f"{indice * passo_base:6.2f}  {colunas}\n")


def main():
    """Executa as análises, imprime o relatório e salva os arquivos."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    relatorio = ["PPC1 - Sedimentação de esfera: Runge-Kutta de 4a ordem (variáveis adimensionais)"]
    relatorio += analise_stokes()
    relatorio += ["", "=" * 78, "ITEM 2 - Efeito do passo de tempo h", "=" * 78]
    relatorio += analise_refinamento(stokes_refinamento, 0.0, "Convergência (Stokes)")
    relatorio += analise_refinamento(stokes_refinamento, reynolds_refinamento, "Convergência (Oseen)")
    relatorio += analise_estabilidade()
    relatorio += analise_oseen()
    relatorio += analise_solucao_analitica()
    relatorio += analise_desvio()

    texto = "\n".join(relatorio)
    print(texto)
    with open(os.path.join(pasta_de_saida, "resultados.txt"), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")
    salvar_dados(pasta_de_saida)


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
