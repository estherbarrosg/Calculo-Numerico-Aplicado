"""
graficos.py

Gera as figuras do PPC1 e salva em outputs/:
    comparacao_stokes.png    : RK4 x solução analítica de Stokes para vários St (Re -> 0)
    refinamento_passo.png    : erro máximo x h (ordem 4) e estabilidade para St pequeno
    validacao_oseen.png      : RK4 x Riccati para vários Re_s e o erro absoluto
    desvio_reynolds.png      : v*(t*) para vários Re_s e o desvio em relação a Stokes

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta PPC_01_Sedimentacao_Esfera_RK4):
    python graficos.py
"""

import os

import matplotlib
matplotlib.use("Agg")   # gera arquivos sem abrir janela (funciona em qualquer máquina)
import matplotlib.pyplot as plt

# A configuração e as funções de cálculo vêm do main.py, para que os gráficos
# usem exatamente os mesmos dados do relatório.
from main import (
    passo_base, tempo_final, numeros_stokes,
    stokes_refinamento, tempo_final_refinamento, passos_refinamento, reynolds_refinamento,
    stokes_estabilidade, tempo_final_estabilidade,
    stokes_oseen, reynolds_oseen, reynolds_comparacao,
    resolver_caso, solucao_exata, erro_maximo,
)

# Cores em ordem fixa (paleta categórica); a mesma ordem vale em todas as figuras.
CORES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#6a4ce2"]
ESPESSURA_LINHA = 2.0
INTERVALO_MARCADORES = 50   # um marcador a cada 50 pontos (0,5 de t*) nas curvas numéricas


def salvar(figura, pasta_de_saida, nome_arquivo):
    """Ajusta o layout e grava a figura em outputs/."""
    figura.tight_layout()
    figura.savefig(os.path.join(pasta_de_saida, nome_arquivo), dpi=150)
    plt.close(figura)


def desenhar_comparacao(ax, casos, tempo_maximo):
    """
    Desenha, para cada caso (St, Re_s), a curva exata (linha) e o RK4 (marcadores).
    `casos` é uma lista de tuplas (St, Re_s, rótulo).
    """
    # Uma curva RK4 e a solução exata por caso (St, Re)
    for cor, (stokes, reynolds, rotulo) in zip(CORES, casos):
        tempos, velocidades = resolver_caso(stokes, reynolds, passo_base, tempo_maximo)
        exata = [solucao_exata(t, stokes, reynolds) for t in tempos]
        ax.plot(tempos, exata, color=cor, linewidth=ESPESSURA_LINHA, label=rotulo)
        ax.plot(tempos[::INTERVALO_MARCADORES], velocidades[::INTERVALO_MARCADORES], "o",
                color=cor, markersize=6, markerfacecolor="white", markeredgewidth=1.5)


def figura_stokes(pasta_de_saida):
    """Item 1: RK4 x Stokes para vários St."""
    figura, ax = plt.subplots(figsize=(7.5, 4.8))
    casos = [(stokes, 0.0, f"St = {stokes:g}") for stokes in numeros_stokes]
    desenhar_comparacao(ax, casos, tempo_final)
    ax.set_xlabel(r"$t^* = t\,U_s/a$")
    ax.set_ylabel(r"$v^*_z = v_z/U_s$")
    ax.set_title(r"Re $\to$ 0: linha = solução exata, círculos = RK4 ($h = 0{,}01$)")
    ax.axhline(1.0, color="gray", linewidth=0.8, linestyle=":")
    ax.set_xlim(0.0, 12.0)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right")
    salvar(figura, pasta_de_saida, "comparacao_stokes.png")


def figura_refinamento(pasta_de_saida):
    """Item 2: erro x h (esquerda) e instabilidade para h/St grande (direita)."""
    figura, (ax_erro, ax_estab) = plt.subplots(1, 2, figsize=(12, 4.8))

    # Painel esquerdo: erro máximo contra o passo, em escala log-log
    for cor, reynolds, rotulo in [(CORES[0], 0.0, r"Re$_s$ = 0 (Stokes)"),
                                  (CORES[1], reynolds_refinamento, f"Re$_s$ = {reynolds_refinamento:g} (Oseen)")]:
        erros = []
        # Erro máximo para cada passo h, para ver a inclinação 4 no gráfico log-log
        for passo in passos_refinamento:
            tempos, velocidades = resolver_caso(stokes_refinamento, reynolds, passo, tempo_final_refinamento)
            erros.append(erro_maximo(tempos, velocidades, stokes_refinamento, reynolds))
        ax_erro.loglog(passos_refinamento, erros, "o-", color=cor, linewidth=ESPESSURA_LINHA,
                       markersize=7, label=rotulo)
    # Reta de referência de inclinação 4, ancorada no menor passo do caso de Stokes
    passo_ref = [passos_refinamento[0], passos_refinamento[-1]]
    tempos_ref, velocidades_ref = resolver_caso(stokes_refinamento, 0.0, passo_ref[1], tempo_final_refinamento)
    erro_ancora = erro_maximo(tempos_ref, velocidades_ref, stokes_refinamento, 0.0)
    ax_erro.loglog(passo_ref, [erro_ancora * (p / passo_ref[1]) ** 4 for p in passo_ref], "--",
                   color="gray", linewidth=1.5, label=r"inclinação 4 ($\propto h^4$)")
    ax_erro.set_xlabel("passo de tempo $h$")
    ax_erro.set_ylabel(r"erro máximo $|v^*_{RK4} - v^*_{exata}|$")
    ax_erro.set_title(f"Convergência do RK4 (St = {stokes_refinamento:g})")
    ax_erro.grid(alpha=0.3, which="both")
    ax_erro.legend()

    # Painel direito: St pequeno, passos abaixo e acima do limite h/St = 2,785
    tempos_exata = [i * 0.01 for i in range(round(tempo_final_estabilidade / 0.01) + 1)]
    ax_estab.plot(tempos_exata, [solucao_exata(t, stokes_estabilidade, 0.0) for t in tempos_exata],
                  color="black", linewidth=1.5, label="exata")
    passos_mostrados = [0.05, 0.25, 0.3]   # h/St = 0,5 (preciso), 2,5 (estável, impreciso) e 3 (instável)
    # Trajetórias com passos cada vez maiores, para mostrar quando o RK4 fica instável
    for cor, passo in zip(CORES, passos_mostrados):
        tempos, velocidades = resolver_caso(stokes_estabilidade, 0.0, passo, tempo_final_estabilidade)
        ax_estab.plot(tempos, velocidades, "o-", color=cor, linewidth=ESPESSURA_LINHA, markersize=5,
                      label=f"RK4, $h/St$ = {passo / stokes_estabilidade:g}")
    ax_estab.set_ylim(-3.0, 3.0)
    ax_estab.set_xlabel(r"$t^*$")
    ax_estab.set_ylabel(r"$v^*_z$")
    ax_estab.set_title(f"Estabilidade (St = {stokes_estabilidade:g}): limite teórico $h/St$ < 2,785")
    ax_estab.grid(alpha=0.3)
    ax_estab.legend(loc="upper left")
    salvar(figura, pasta_de_saida, "refinamento_passo.png")


def figura_oseen(pasta_de_saida):
    """Itens 3 e 4: RK4 x Riccati e erro absoluto."""
    figura, (ax_curvas, ax_erro) = plt.subplots(1, 2, figsize=(12, 4.8))
    casos = [(stokes_oseen, reynolds, f"Re$_s$ = {reynolds:g}") for reynolds in reynolds_oseen]
    desenhar_comparacao(ax_curvas, casos, tempo_final)
    ax_curvas.set_xlabel(r"$t^*$")
    ax_curvas.set_ylabel(r"$v^*_z$")
    ax_curvas.set_title(f"Oseen (St = {stokes_oseen:g}): linha = Riccati, círculos = RK4")
    ax_curvas.grid(alpha=0.3)
    ax_curvas.legend(loc="lower right")

    # Erro do RK4 contra a solução de Oseen, um Reynolds por curva
    for cor, reynolds in zip(CORES, reynolds_oseen):
        tempos, velocidades = resolver_caso(stokes_oseen, reynolds, passo_base, tempo_final)
        erros = [abs(v - solucao_exata(t, stokes_oseen, reynolds)) for t, v in zip(tempos, velocidades)]
        ax_erro.semilogy(tempos, erros, color=cor, linewidth=ESPESSURA_LINHA, label=f"Re$_s$ = {reynolds:g}")
    ax_erro.set_xlabel(r"$t^*$")
    ax_erro.set_ylabel(r"$|v^*_{RK4} - v^*_{Riccati}|$")
    ax_erro.set_title(f"Erro absoluto do RK4 ($h$ = {passo_base})")
    ax_erro.grid(alpha=0.3, which="both")
    ax_erro.legend()
    salvar(figura, pasta_de_saida, "validacao_oseen.png")


def figura_desvio(pasta_de_saida):
    """Item 5: v*(t*) para vários Re_s e desvio relativo a Stokes."""
    figura, (ax_curvas, ax_desvio) = plt.subplots(1, 2, figsize=(12, 4.8))
    _, velocidades_stokes = resolver_caso(stokes_oseen, 0.0, passo_base, tempo_final)
    # Uma curva de velocidade por Reynolds, comparada com o caso de Stokes
    for cor, reynolds in zip(CORES, reynolds_comparacao):
        tempos, velocidades = resolver_caso(stokes_oseen, reynolds, passo_base, tempo_final)
        rotulo = r"Re$_s$ = 0 (Stokes)" if reynolds == 0.0 else f"Re$_s$ = {reynolds:g}"
        ax_curvas.plot(tempos, velocidades, color=cor, linewidth=ESPESSURA_LINHA, label=rotulo)
        # Para Re > 0 calcula o desvio percentual em relação à curva de Stokes (Re = 0)
        if reynolds > 0.0:
            desvios = [100.0 * (v - vs) / vs if vs > 0.0 else 0.0
                       for v, vs in zip(velocidades, velocidades_stokes)]
            ax_desvio.plot(tempos, desvios, color=cor, linewidth=ESPESSURA_LINHA, label=rotulo)
    ax_curvas.set_xlim(0.0, 10.0)
    ax_curvas.set_xlabel(r"$t^*$")
    ax_curvas.set_ylabel(r"$v^*_z$")
    ax_curvas.set_title(f"Sedimentação para vários Re$_s$ (St = {stokes_oseen:g})")
    ax_curvas.grid(alpha=0.3)
    ax_curvas.legend(loc="lower right")

    ax_desvio.set_xlim(0.0, 10.0)
    ax_desvio.set_xlabel(r"$t^*$")
    ax_desvio.set_ylabel(r"$(v^* - v^*_{Stokes})\,/\,v^*_{Stokes}$  [%]")
    ax_desvio.set_title(r"Desvio relativo ao limite Re $\to$ 0")
    ax_desvio.grid(alpha=0.3)
    ax_desvio.legend(loc="lower left")
    salvar(figura, pasta_de_saida, "desvio_reynolds.png")


def main():
    """Gera as quatro figuras."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)
    figura_stokes(pasta_de_saida)
    figura_refinamento(pasta_de_saida)
    figura_oseen(pasta_de_saida)
    figura_desvio(pasta_de_saida)


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
