"""
main.py

PPC surpresa - Método de Gauss-Seidel: condução de calor em uma placa.

O que este script faz:
    1. Resolve a placa para n = 5, 10 e 20 nós internos por direção, informando
       iterações, erro final, resíduo máximo e a temperatura do nó central (n = 5);
    2. Salva a matriz de temperaturas (com as bordas) de cada malha em outputs/;
    3. Valida a solução com a solução analítica (série de Fourier) e com a
       temperatura central, que vale 40 °C por simetria;
    4. Testa o Gauss-Seidel genérico, com relaxamento, em um sistema 3x3;
    5. Imprime tudo no console e salva o mesmo relatório em outputs/resultados.txt.

O problema físico está em problema_placa.py e o método em gauss_seidel.py.

Como executar (dentro da pasta PPC_Surpresa_Gauss_Seidel_Placa):
    python main.py
"""

import os  # biblioteca padrão do Python, usada só para montar o caminho da pasta outputs

from problema_placa import criar_placa, lado_placa, temperatura_analitica
from gauss_seidel import (
    gauss_seidel_malha_2d,
    residuo_maximo_malha,
    gauss_seidel_sistema,
    residuo_maximo_sistema,
)

# ---------------------------------------------------------------------------
# Configuração (dados de entrada da atividade)
# ---------------------------------------------------------------------------
valores_n = [5, 10, 20]        # nós internos por direção
tolerancia = 1e-6              # critério de parada: maior variação entre varreduras [°C]
max_iteracoes = 100000         # evita laço infinito caso o método não convirja

numero_termos_serie = 400      # termos da série analítica (usa só os de índice ímpar)
limite_regiao_central = 0.25   # região central: limite <= x, y <= 1 - limite [m]

# Sistema 3x3 diagonalmente dominante, para testar o Gauss-Seidel genérico
matriz_exemplo = [[8.0, -1.0, 2.0],
                  [-2.0, 10.0, -3.0],
                  [1.0, 2.0, 12.0]]
vetor_exemplo = [20.0, 33.0, 40.0]
tolerancia_exemplo = 1e-6      # erro relativo (fração)
max_iteracoes_exemplo = 100
fatores_relaxamento = [0.8, 1.0, 1.1, 1.2]


def resolver_placa(n):
    """
    Cria a placa com n nós internos por direção e a resolve por Gauss-Seidel.

    Entrada:
        n : número de nós internos por direção

    Saída:
        tupla (temperaturas, iterações, erro final, convergiu)
    """
    return gauss_seidel_malha_2d(criar_placa(n), tolerancia, max_iteracoes)


def erros_contra_solucao_analitica(temperaturas, n):
    """
    Compara a solução numérica com a analítica nos nós internos.

    Entradas:
        temperaturas : matriz (n+2) x (n+2) com a solução numérica
        n            : número de nós internos por direção

    Saída:
        tupla (erro máximo na região central, erro máximo em todos os nós) [°C]
    """
    espacamento = lado_placa / (n + 1)
    erro_central = 0.0
    erro_total = 0.0
    # Percorre todos os nós internos da malha
    for j in range(1, n + 1):
        # (linhas j e colunas i), comparando com a solução analítica em série
        for i in range(1, n + 1):
            x = i * espacamento
            y = j * espacamento
            erro = abs(temperaturas[j][i] - temperatura_analitica(x, y, numero_termos_serie))
            erro_total = max(erro_total, erro)
            dentro_da_regiao = (limite_regiao_central <= x <= lado_placa - limite_regiao_central
                                and limite_regiao_central <= y <= lado_placa - limite_regiao_central)
            # Na região central não há a descontinuidade dos cantos: ali o erro mede só a malha
            if dentro_da_regiao:
                erro_central = max(erro_central, erro)
    return erro_central, erro_total


def formatar_matriz_placa(temperaturas):
    """
    Converte a matriz de temperaturas em linhas de texto, com a borda superior
    (j máximo) na primeira linha e a borda inferior (j = 0) na última, como na
    figura do enunciado.

    Entrada:
        temperaturas : matriz indexada por [j][i]

    Saída:
        lista de strings
    """
    return [" ".join(f"{valor:7.2f}" for valor in linha) for linha in reversed(temperaturas)]


def salvar_arquivo(nome_arquivo, texto):
    """
    Salva um texto em outputs/, ao lado deste script, não importa de qual pasta
    o programa foi executado.

    Entradas:
        nome_arquivo : nome do arquivo de saída
        texto        : conteúdo a salvar
    """
    pasta_do_script = os.path.dirname(os.path.abspath(__file__))
    pasta_de_saida = os.path.join(pasta_do_script, "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)  # cria a pasta se ela não existir
    with open(os.path.join(pasta_de_saida, nome_arquivo), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")


def main():
    """Resolve a placa para cada malha, valida e gera o relatório."""
    relatorio = [
        "PPC SURPRESA - MÉTODO DE GAUSS-SEIDEL: CONDUÇÃO DE CALOR EM UMA PLACA",
        "Placa de 1 m x 1 m: borda inferior a 100 °C, demais bordas a 20 °C",
        "",
        f"Critério de parada: variação máxima entre varreduras < {tolerancia:.0e} °C "
        f"(máximo de {max_iteracoes} iterações)",
        "",
        f"{'n':>3} | {'h (m)':>8} | {'Iterações':>9} | {'Convergiu':>9} | "
        f"{'Erro final':>10} | {'Máx. |r|':>9}",
        "-" * 64,
    ]

    solucoes = {}
    # Resolve a placa para cada tamanho de malha e guarda o resultado
    for n in valores_n:
        temperaturas, iteracoes, erro_final, convergiu = resolver_placa(n)
        solucoes[n] = temperaturas
        relatorio.append(f"{n:3d} | {lado_placa / (n + 1):8.5f} | {iteracoes:9d} | "
                         f"{'sim' if convergiu else 'não':>9} | {erro_final:10.2e} | "
                         f"{residuo_maximo_malha(temperaturas):9.2e}")

        # Item (a): matriz de temperaturas, com as bordas, em arquivo de dados
        salvar_arquivo(f"temperaturas_n{n}.txt",
                       "\n".join(formatar_matriz_placa(temperaturas)))

    # Temperatura do nó central para n = 5. Em Python (índices a partir de 0) é
    # o nó [3][3], que corresponde a T(4,4) da notação do enunciado (índices a partir de 1).
    centro = solucoes[5][3][3]
    centro_analitico = temperatura_analitica(0.5, 0.5, numero_termos_serie)
    relatorio.extend([
        "",
        f"Temperatura do nó central (n = 5): T = {centro:.4f} °C "
        f"[nó [3][3] em Python, T(4,4) no enunciado]",
        "",
        "TEMPERATURAS PARA n = 5 (primeira linha: borda superior; última: borda inferior) [°C]",
        "",
    ])
    relatorio.extend(formatar_matriz_placa(solucoes[5]))

    relatorio.extend([
        "",
        "VALIDAÇÃO",
        "",
        f"Temperatura central analítica (série de Fourier): {centro_analitico:.4f} °C "
        f"(por simetria, é a média das quatro bordas: (100 + 20 + 20 + 20)/4 = 40 °C)",
        f"Diferença para o valor numérico (n = 5): {abs(centro - centro_analitico):.2e} °C",
        "",
        f"{'n':>3} | {'Erro máx. região central (°C)':>29} | {'Erro máx. todos os nós (°C)':>28}",
        "-" * 67,
    ])
    # Uma linha da tabela de erros por tamanho de malha
    for n in valores_n:
        erro_central, erro_total = erros_contra_solucao_analitica(solucoes[n], n)
        relatorio.append(f"{n:3d} | {erro_central:29.4f} | {erro_total:28.4f}")
    relatorio.append("")
    relatorio.append(f"Região central: {limite_regiao_central} <= x, y <= "
                     f"{lado_placa - limite_regiao_central} m.")

    # Teste do Gauss-Seidel genérico, com relaxamento
    relatorio.extend([
        "",
        "GAUSS-SEIDEL GENÉRICO COM RELAXAMENTO (sistema 3x3, tolerância relativa "
        f"{tolerancia_exemplo:.0e})",
        "",
        f"{'lambda':>6} | {'Iterações':>9} | {'x1':>10} | {'x2':>10} | {'x3':>10} | {'Máx. |r|':>9}",
        "-" * 70,
    ])
    # Resolve o mesmo sistema com cada fator de relaxação para comparar o número de iterações
    for fator in fatores_relaxamento:
        solucao, historico, convergiu = gauss_seidel_sistema(
            matriz_exemplo, vetor_exemplo, tolerancia_exemplo, max_iteracoes_exemplo, fator)
        relatorio.append(f"{fator:6.1f} | {len(historico):9d} | {solucao[0]:10.6f} | "
                         f"{solucao[1]:10.6f} | {solucao[2]:10.6f} | "
                         f"{residuo_maximo_sistema(matriz_exemplo, solucao, vetor_exemplo):9.2e}")

    texto_relatorio = "\n".join(relatorio)
    print(texto_relatorio)
    salvar_arquivo("resultados.txt", texto_relatorio)


# ---------------------------------------------------------------------------
# QUESTÕES RÁPIDAS DO ENUNCIADO (respostas em comentários, como solicitado)
#
# a) Por que as temperaturas das bordas não são atualizadas?
#    As bordas são as condições de contorno do problema: temperaturas impostas
#    e conhecidas desde o início (100 °C embaixo e 20 °C nas demais). Elas não
#    são incógnitas. A equação "média dos quatro vizinhos" só vale nos nós
#    internos, e o objetivo é descobrir a temperatura somente neles. Por isso
#    os laços em gauss_seidel_malha_2d() percorrem só os índices 1 até n.
#
# b) O que diferencia a atualização de Gauss-Seidel da de Jacobi?
#    No Jacobi, todos os nós de uma varredura são calculados apenas com os
#    valores da varredura ANTERIOR (é preciso guardar uma matriz extra). No
#    Gauss-Seidel, cada nó usa imediatamente os valores que acabaram de ser
#    atualizados na mesma varredura (aqui, os vizinhos da esquerda e de baixo).
#    Isso dispensa a matriz extra e, em geral, converge em cerca da metade das
#    iterações do Jacobi.
#
# c) Como o número de iterações muda quando a malha é refinada?
#    Aumenta bastante. Nesta execução: n = 5 precisou de 56 iterações,
#    n = 10 de 178 e n = 20 de 598 (ver outputs/resultados.txt). Dobrar n
#    multiplica as iterações por um fator próximo de 4 (3,2 e 3,4 aqui), isto
#    é, o número de iterações cresce aproximadamente com 1/h^2. Com nós mais
#    próximos, a informação das bordas leva mais varreduras para se propagar
#    até o centro da placa. Além disso, cada varredura também fica mais cara,
#    porque há n^2 nós para atualizar.
# ---------------------------------------------------------------------------


# Este bloco só executa quando o arquivo é rodado diretamente
# (python main.py). Se outro arquivo importar este módulo, por exemplo o
# graficos.py para reaproveitar a configuração, o main() não roda sozinho.
if __name__ == "__main__":
    main()
