"""
main.py

Atividade prática 04 - Método de Müller para a profundidade crítica em um canal
trapezoidal.

O que este script faz:
    1. Valida o polinômio (coeficientes do enunciado e forma expandida x fatorada);
    2. Resolve o problema para Q = 20 m^3/s com Müller, confere o número de
       Froude e a admissibilidade física da raiz;
    3. Valida o método com um caso de solução analítica (canal retangular, z = 0);
    4. Repete o cálculo com outras aproximações iniciais (questão f);
    5. Varre as vazões de 5 a 40 m^3/s e salva o arquivo outputs/hc_vs_q.txt;
    6. Imprime tudo no console e salva o mesmo relatório em outputs/resultados.txt.

O problema físico está em problema_canal_trapezoidal.py e o método em
metodo_muller.py.

Como executar (dentro da pasta 04_Muller_Canal_Critico):
    python main.py
"""

import os  # biblioteca padrão do Python, usada só para montar o caminho da pasta outputs

from problema_canal_trapezoidal import (
    largura_fundo_canal,
    inclinacao_lateral_canal,
    aceleracao_gravidade,
    coeficientes_polinomio,
    funcao_polinomial,
    funcao_forma_fatorada,
    froude_ao_quadrado,
)
from metodo_muller import muller

# ---------------------------------------------------------------------------
# Configuração do método (dados de entrada da atividade)
# ---------------------------------------------------------------------------
vazao_teste = 20.0                    # Q do primeiro teste [m^3/s]
chute_inicial = (0.5, 1.0, 1.5)       # H0, H1, H2 iniciais [m]
tolerancia = 1e-8                     # critério de parada: |H3 - H2| < tolerancia [m]
max_iteracoes = 50                    # evita laço infinito caso o método não convirja
tolerancia_parte_imaginaria = 1e-8    # abaixo disso, a raiz é considerada real

# Outras aproximações iniciais (H0, H1, H2) [m], para a questão (f)
chutes_alternativos = [
    (1.0, 2.0, 3.0),
    (0.5, 1.5, 2.5),
    (0.1, 0.3, 0.6),
    (2.0, 3.0, 4.0),
]

# Vazões da varredura [m^3/s]
vazoes_varredura = [5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0]

# Polinômio de verificação dado no enunciado, para Q = 20 m^3/s:
# 33,10875 H^6 + 264,87 H^5 + 706,32 H^4 + 627,84 H^3 - 1200 H - 1600
coeficientes_enunciado = (33.10875, 264.87, 706.32, 627.84, 0.0, -1200.0, -1600.0)

# Profundidades usadas para comparar a forma expandida com a forma fatorada [m]
profundidades_conferencia = [0.5, 1.0, 1.5, 2.0]


def resolver_vazao(vazao, largura_fundo, inclinacao_lateral, gravidade, chute0, chute1, chute2):
    """
    Resolve f(H) = 0 pelo método de Müller para uma vazão dada.

    Entradas:
        vazao                          : vazão Q [m^3/s]
        largura_fundo, inclinacao_lateral, gravidade : dados do canal
        chute0, chute1, chute2         : aproximações iniciais H0, H1, H2 [m]

    Saída:
        tupla (raiz, historico, convergiu) devolvida por muller()
    """
    # funcao_polinomial recebe vários parâmetros, mas muller() espera uma
    # função só de H. A "lambda" fixa Q, b, z e g e deixa só H livre.
    funcao_de_h = lambda profundidade: funcao_polinomial(
        profundidade, vazao, largura_fundo, inclinacao_lateral, gravidade)

    return muller(funcao_de_h, chute0, chute1, chute2, tolerancia, max_iteracoes)


def raiz_admissivel(raiz):
    """
    Uma profundidade só tem sentido físico se for real e positiva.

    Entrada:
        raiz : número complexo devolvido por muller()

    Saída:
        True se a raiz é real (parte imaginária desprezível) e maior que zero
    """
    return abs(raiz.imag) < tolerancia_parte_imaginaria and raiz.real > 0.0


def varrer_vazoes(vazoes):
    """
    Calcula a profundidade crítica para cada vazão, com o chute inicial padrão.

    Entrada:
        vazoes : lista de vazões Q [m^3/s]

    Saída:
        lista de tuplas (Q, Hc, iterações)
    """
    resultados = []
    # Resolve a profundidade crítica para cada vazão da varredura
    for vazao in vazoes:
        raiz, historico, convergiu = resolver_vazao(
            vazao, largura_fundo_canal, inclinacao_lateral_canal,
            aceleracao_gravidade, *chute_inicial)
        resultados.append((vazao, raiz.real, len(historico)))
    return resultados


def formatar_tabela_iteracoes(historico):
    """
    Converte o histórico do método em linhas de texto alinhadas em colunas.

    Entrada:
        historico : lista de tuplas devolvida por muller()

    Saída:
        lista de strings (cabeçalho, separador e uma linha por iteração)
    """
    cabecalho = (f"{'k':>3} | {'H0':>9} | {'H1':>9} | {'H2':>9} | {'H3':>9} | "
                 f"{'f(H3)':>11} | {'Erro':>10}")
    linhas = [cabecalho, "-" * len(cabecalho)]

    # Uma linha da tabela por iteração registrada no histórico
    for k, h0, h1, h2, h3, f_h3, erro in historico:
        # Mostra só a parte real das aproximações (nesta execução são reais)
        linhas.append(f"{k:3d} | {h0.real:9.6f} | {h1.real:9.6f} | {h2.real:9.6f} | "
                      f"{h3.real:9.6f} | {f_h3.real:11.2e} | {erro:10.2e}")

    return linhas


def validar_polinomio():
    """
    Valida o polinômio: (1) coeficientes contra os do enunciado, para Q = 20;
    (2) forma expandida contra a forma fatorada g*A^3 - Q^2*T.

    Saída:
        lista de strings
    """
    coeficientes = coeficientes_polinomio(vazao_teste, largura_fundo_canal,
                                          inclinacao_lateral_canal, aceleracao_gravidade)
    nomes = ["a6", "a5", "a4", "a3", "a2", "a1", "a0"]

    linhas = [f"{'Coef.':>5} | {'Enunciado':>12} | {'Calculado':>12} | {'Diferença':>10}",
              "-" * 50]
    maior_diferenca_coeficientes = 0.0
    # Compara cada coeficiente do polinômio com o valor dado no enunciado
    for nome, de_referencia, calculado in zip(nomes, coeficientes_enunciado, coeficientes):
        diferenca = abs(calculado - de_referencia)
        maior_diferenca_coeficientes = max(maior_diferenca_coeficientes, diferenca)
        linhas.append(f"{nome:>5} | {de_referencia:12.5f} | {calculado:12.5f} | {diferenca:10.2e}")

    maior_diferenca_forma = 0.0
    # Confere que o polinômio expandido e a equação original dão o mesmo valor em várias profundidades
    for profundidade in profundidades_conferencia:
        expandida = funcao_polinomial(profundidade, vazao_teste, largura_fundo_canal,
                                      inclinacao_lateral_canal, aceleracao_gravidade)
        fatorada = funcao_forma_fatorada(profundidade, vazao_teste, largura_fundo_canal,
                                         inclinacao_lateral_canal, aceleracao_gravidade)
        maior_diferenca_forma = max(maior_diferenca_forma, abs(expandida - fatorada))

    linhas.append("")
    linhas.append(f"Maior diferença entre os coeficientes: {maior_diferenca_coeficientes:.2e}")
    linhas.append(f"Maior diferença entre forma expandida e forma fatorada "
                  f"(H = 0,5 a 2,0 m): {maior_diferenca_forma:.2e}")
    return linhas


def validar_canal_retangular():
    """
    Valida o método com um caso de solução analítica: canal retangular (z = 0).
    Nesse caso, Fr^2 = 1 dá Hc = (Q^2 / (g*b^2))^(1/3).

    Saída:
        lista de strings
    """
    raiz, historico, convergiu = resolver_vazao(
        vazao_teste, largura_fundo_canal, 0.0, aceleracao_gravidade, *chute_inicial)
    solucao_analitica = (vazao_teste ** 2
                         / (aceleracao_gravidade * largura_fundo_canal ** 2)) ** (1.0 / 3.0)

    return [f"Hc por Müller (z = 0)       = {raiz.real:.8f} m ({len(historico)} iterações)",
            f"Hc analítica (z = 0)        = {solucao_analitica:.8f} m",
            f"Diferença                   = {abs(raiz.real - solucao_analitica):.2e} m"]


def formatar_chutes_alternativos():
    """
    Repete o cálculo para Q = 20 m^3/s com outras aproximações iniciais.

    Saída:
        lista de strings (cabeçalho, separador e uma linha por conjunto de chutes)
    """
    cabecalho = (f"{'H0':>5} | {'H1':>5} | {'H2':>5} | {'Iter.':>5} | "
                 f"{'Raiz encontrada':>26} | Raiz admissível?")
    linhas = [cabecalho, "-" * len(cabecalho)]

    todos_os_chutes = [chute_inicial] + chutes_alternativos
    # Roda Müller a partir de cada trio de chutes para testar a sensibilidade ao chute inicial
    for chute0, chute1, chute2 in todos_os_chutes:
        raiz, historico, convergiu = resolver_vazao(
            vazao_teste, largura_fundo_canal, inclinacao_lateral_canal,
            aceleracao_gravidade, chute0, chute1, chute2)
        raiz_texto = f"{raiz.real:+.6f} {raiz.imag:+.6f}i"
        # Classifica a raiz obtida: sem convergência, fisicamente admissível ou descartada
        if not convergiu:
            admissivel = "não convergiu"
        # Raiz real e positiva: é uma profundidade possível
        elif raiz_admissivel(raiz):
            admissivel = "sim"
        else:
            admissivel = "não"
        linhas.append(f"{chute0:5.1f} | {chute1:5.1f} | {chute2:5.1f} | {len(historico):5d} | "
                      f"{raiz_texto:>26} | {admissivel}")

    return linhas


def salvar_texto(nome_arquivo, texto):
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
    """Resolve o problema do canal pelo método de Müller e gera o relatório."""
    raiz, historico, convergiu = resolver_vazao(
        vazao_teste, largura_fundo_canal, inclinacao_lateral_canal,
        aceleracao_gravidade, *chute_inicial)

    relatorio = [
        "ATIVIDADE 04 - MÉTODO DE MÜLLER",
        "Profundidade crítica em um canal trapezoidal",
        "",
        f"Dados: b = {largura_fundo_canal} m | z = {inclinacao_lateral_canal} | "
        f"g = {aceleracao_gravidade} m/s^2 | Q = {vazao_teste} m^3/s",
        "",
        "VALIDAÇÃO DO POLINÔMIO (Q = 20 m^3/s)",
        "",
    ]
    relatorio.extend(validar_polinomio())

    relatorio.extend([
        "",
        f"MÉTODO DE MÜLLER (H0, H1, H2 = {chute_inicial[0]}, {chute_inicial[1]}, "
        f"{chute_inicial[2]} m; critério |H3 - H2| < {tolerancia:.0e} m)",
        "",
    ])
    relatorio.extend(formatar_tabela_iteracoes(historico))
    relatorio.append("")

    # Convergiu: confere a raiz pelo número de Froude, que deve ser 1 no escoamento crítico
    if convergiu:
        profundidade_critica = raiz.real
        fr2 = froude_ao_quadrado(profundidade_critica, vazao_teste, largura_fundo_canal,
                                 inclinacao_lateral_canal, aceleracao_gravidade)
        relatorio.append(f"Convergência atingida em {len(historico)} iterações")
        relatorio.append(f"Profundidade crítica: Hc = {profundidade_critica:.6f} m")
        relatorio.append(f"Verificação física: Fr^2 = {fr2:.6f} (esperado: 1)")
        relatorio.append(f"Raiz admissível (real e positiva)? "
                         f"{'sim' if raiz_admissivel(raiz) else 'não'}")
    else:
        relatorio.append(f"ATENÇÃO: o método não convergiu em {max_iteracoes} iterações.")

    relatorio.extend(["", "VALIDAÇÃO DO MÉTODO COM SOLUÇÃO ANALÍTICA (canal retangular)", ""])
    relatorio.extend(validar_canal_retangular())

    relatorio.extend(["", "OUTRAS APROXIMAÇÕES INICIAIS, Q = 20 m^3/s (questão f)", ""])
    relatorio.extend(formatar_chutes_alternativos())

    # Varredura de vazões: resolve um novo polinômio para cada Q
    varredura = varrer_vazoes(vazoes_varredura)
    relatorio.extend(["", "PROFUNDIDADE CRÍTICA PARA DIFERENTES VAZÕES", ""])
    relatorio.append(f"{'Q (m^3/s)':>10} | {'Hc (m)':>10} | {'Iterações':>9}")
    relatorio.append("-" * 36)
    # Uma linha da tabela por vazão da varredura
    for vazao, profundidade, n_iteracoes in varredura:
        relatorio.append(f"{vazao:10.1f} | {profundidade:10.6f} | {n_iteracoes:9d}")

    texto_relatorio = "\n".join(relatorio)
    print(texto_relatorio)
    salvar_texto("resultados.txt", texto_relatorio)

    # Arquivo de duas colunas (Q e Hc) pedido no enunciado
    linhas_dados = ["# Q(m^3/s)  Hc(m)"]
    # Grava os pares (vazão, profundidade crítica) para o gráfico
    for vazao, profundidade, n_iteracoes in varredura:
        linhas_dados.append(f"{vazao:9.1f}  {profundidade:.6f}")
    salvar_texto("hc_vs_q.txt", "\n".join(linhas_dados))


# Este bloco só executa quando o arquivo é rodado diretamente
# (python main.py). Se outro arquivo importar este módulo, por exemplo o
# graficos.py para reaproveitar a configuração, o main() não roda sozinho.
if __name__ == "__main__":
    main()
