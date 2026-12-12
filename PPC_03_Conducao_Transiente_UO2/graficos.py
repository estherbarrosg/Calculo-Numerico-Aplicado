"""
graficos.py

Gera as figuras do PPC3 (item 3 do enunciado: formas de representação visual)
e salva em outputs/:
    validacao_sem_geracao.png : perfis numéricos x exatos (q = 0) e erro máximo no tempo
    perfis_com_geracao.png    : perfis de temperatura e evolução do centro e da superfície
    campo_termico.png         : mapa de cores posição x tempo
    ordens_de_convergencia.png: erro x dt (ordem 1) e erro x dx (ordem 2)
    evolucao_temperatura.gif  : animação do perfil de temperatura

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).
A animação usa o gravador GIF do próprio matplotlib (Pillow, que o acompanha).

Como executar (dentro da pasta PPC_03_Conducao_Transiente_UO2):
    python graficos.py
"""

import os

import matplotlib
matplotlib.use("Agg")   # gera arquivos sem abrir janela (funciona em qualquer máquina)
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter

# A configuração e as funções de cálculo vêm do main.py, para que os gráficos
# usem exatamente os mesmos dados do relatório.
from main import (
    calcular_validacao_sem_geracao, erro_da_simulacao, indice_do_tempo,
    nos_para_ordem_no_tempo, passos_para_ordem_no_tempo,
    passo_para_ordem_no_espaco, nos_para_ordem_no_espaco,
)
from placa_transiente import simular
from problema_combustivel import (
    geracao_interna, meia_espessura, temperatura_inicial, temperatura_inicial_validacao,
    numero_de_nos, passo_de_tempo, tempo_total,
)
from solucoes_analiticas import temperatura_exata, temperatura_estacionaria

# Cores em ordem fixa (paleta categórica)
CORES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#6a4ce2", "#ec4647"]
ESPESSURA_LINHA = 2.0
instantes_validacao = [0.5, 2.0, 5.0, 10.0, 20.0]        # [s] perfis da figura de validação
instantes_perfis = [0.0, 1.0, 3.0, 5.0, 10.0, 30.0, 60.0]   # [s] perfis do caso com geração
passo_de_exibicao_gif = 2         # a cada quantos passos de tempo (rápidos) uma imagem é gravada


def salvar(figura, pasta_de_saida, nome_arquivo):
    """Ajusta o layout e grava a figura em outputs/."""
    figura.tight_layout()
    figura.savefig(os.path.join(pasta_de_saida, nome_arquivo), dpi=150)
    plt.close(figura)


def em_mm(posicoes):
    """Converte posições de metros para milímetros."""
    return [x * 1e3 for x in posicoes]


def figura_validacao(pasta_de_saida):
    """Perfis numéricos (pontos) sobre os exatos (linhas) e erro máximo ao longo do tempo."""
    posicoes, tempos, historico, autovalores, erros_por_passo = calcular_validacao_sem_geracao()
    figura, (ax_perfis, ax_erro) = plt.subplots(1, 2, figsize=(12, 4.8))
    # Um perfil numérico e o exato por instante escolhido
    for cor, instante in zip(CORES, instantes_validacao):
        i = indice_do_tempo(instante, passo_de_tempo)
        exata = temperatura_exata(posicoes, tempos[i], temperatura_inicial_validacao, autovalores)
        ax_perfis.plot(em_mm(posicoes), exata, "-", color=cor, linewidth=ESPESSURA_LINHA)
        ax_perfis.plot(em_mm(posicoes), historico[i], "o", color=cor, markersize=6,
                       markerfacecolor="white", markeredgewidth=1.5, label=f"t = {tempos[i]:g} s")
    ax_perfis.set_xlabel("posição a partir do centro [mm]")
    ax_perfis.set_ylabel("temperatura [°C]")
    ax_perfis.set_title("Sem geração: linha = exata (série), círculos = numérico")
    ax_perfis.grid(alpha=0.3)
    ax_perfis.legend()

    ax_erro.semilogy(tempos[1:], erros_por_passo[1:], color=CORES[0], linewidth=ESPESSURA_LINHA)
    ax_erro.set_xlabel("tempo [s]")
    ax_erro.set_ylabel("erro máximo ao longo da placa [°C]")
    ax_erro.set_title(f"Erro do código com q = 0 (N = {numero_de_nos}, dt = {passo_de_tempo} s)")
    ax_erro.grid(alpha=0.3, which="both")
    salvar(figura, pasta_de_saida, "validacao_sem_geracao.png")


def figura_perfis(posicoes, tempos, historico, pasta_de_saida):
    """Perfis em vários instantes (esquerda) e evolução do centro e da superfície (direita)."""
    estacionaria = temperatura_estacionaria(posicoes, geracao_interna)
    figura, (ax_perfis, ax_tempo) = plt.subplots(1, 2, figsize=(12.5, 4.8))
    # Um perfil de temperatura por instante escolhido
    for cor, instante in zip(CORES, instantes_perfis):
        i = indice_do_tempo(instante, passo_de_tempo)
        ax_perfis.plot(em_mm(posicoes), historico[i], "o-", color=cor, linewidth=ESPESSURA_LINHA,
                       markersize=4, label=f"t = {tempos[i]:g} s")
    ax_perfis.plot(em_mm(posicoes), estacionaria, "--", color="black", linewidth=1.5,
                   label="regime permanente (analítico)")
    ax_perfis.set_xlabel("posição a partir do centro [mm]")
    ax_perfis.set_ylabel("temperatura [°C]")
    ax_perfis.set_title("Perfis de temperatura no combustível (UO$_2$) com geração")
    ax_perfis.grid(alpha=0.3)
    # legenda abaixo do gráfico, para não cobrir as curvas
    ax_perfis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4, fontsize=9)

    ax_tempo.plot(tempos, [linha[0] for linha in historico], color=CORES[0], linewidth=ESPESSURA_LINHA,
                  label="centro ($x = 0$)")
    ax_tempo.plot(tempos, [linha[-1] for linha in historico], color=CORES[1], linewidth=ESPESSURA_LINHA,
                  label="superfície ($x = L$)")
    ax_tempo.axhline(estacionaria[0], color=CORES[0], linestyle="--", linewidth=1.2)
    ax_tempo.axhline(estacionaria[-1], color=CORES[1], linestyle="--", linewidth=1.2)
    ax_tempo.set_xlabel("tempo [s]")
    ax_tempo.set_ylabel("temperatura [°C]")
    ax_tempo.set_title("Evolução temporal (tracejado = regime permanente)")
    ax_tempo.grid(alpha=0.3)
    ax_tempo.legend(loc="center right")
    salvar(figura, pasta_de_saida, "perfis_com_geracao.png")


def figura_campo(posicoes, tempos, historico, pasta_de_saida):
    """Mapa de cores da temperatura em função da posição (horizontal) e do tempo (vertical)."""
    figura, ax = plt.subplots(figsize=(7.5, 5.2))
    imagem = ax.imshow(historico, origin="lower", aspect="auto", cmap="inferno",
                       extent=[0.0, posicoes[-1] * 1e3, tempos[0], tempos[-1]])
    figura.colorbar(imagem, ax=ax).set_label("temperatura [°C]")
    ax.set_xlabel("posição a partir do centro [mm]")
    ax.set_ylabel("tempo [s]")
    ax.set_title("Campo térmico no combustível")
    salvar(figura, pasta_de_saida, "campo_termico.png")


def figura_ordens(pasta_de_saida):
    """Erro contra dt (malha fina) e contra dx (passo pequeno), com retas de referência."""
    _, _, _, autovalores, _ = calcular_validacao_sem_geracao()
    figura, (ax_tempo, ax_espaco) = plt.subplots(1, 2, figsize=(12, 4.6))

    erros_tempo = [erro_da_simulacao(nos_para_ordem_no_tempo, passo, autovalores)
                   for passo in passos_para_ordem_no_tempo]
    ax_tempo.loglog(passos_para_ordem_no_tempo, erros_tempo, "o-", color=CORES[0],
                    linewidth=ESPESSURA_LINHA, markersize=7, label="erro máximo")
    ax_tempo.loglog(passos_para_ordem_no_tempo,
                    [erros_tempo[-1] * p / passos_para_ordem_no_tempo[-1] for p in passos_para_ordem_no_tempo],
                    "--", color="gray", label="inclinação 1 ($\\propto dt$)")
    ax_tempo.set_xlabel("passo de tempo $dt$ [s]")
    ax_tempo.set_ylabel("erro máximo [°C]")
    ax_tempo.set_title(f"Ordem no tempo (N = {nos_para_ordem_no_tempo})")
    ax_tempo.grid(alpha=0.3, which="both")
    ax_tempo.legend()

    espacamentos = [meia_espessura / (n - 1) * 1e3 for n in nos_para_ordem_no_espaco]   # dx em mm
    erros_espaco = [erro_da_simulacao(n, passo_para_ordem_no_espaco, autovalores)
                    for n in nos_para_ordem_no_espaco]
    ax_espaco.loglog(espacamentos, erros_espaco, "o-", color=CORES[1],
                     linewidth=ESPESSURA_LINHA, markersize=7, label="erro máximo")
    ax_espaco.loglog(espacamentos, [erros_espaco[0] * (dx / espacamentos[0]) ** 2 for dx in espacamentos],
                     "--", color="gray", label="inclinação 2 ($\\propto dx^2$)")
    ax_espaco.set_xlabel("espaçamento $dx$ [mm]")
    ax_espaco.set_ylabel("erro máximo [°C]")
    ax_espaco.set_title(f"Ordem no espaço ($dt$ = {passo_para_ordem_no_espaco:g} s)")
    ax_espaco.grid(alpha=0.3, which="both")
    ax_espaco.legend()
    salvar(figura, pasta_de_saida, "ordens_de_convergencia.png")


def animacao(posicoes, tempos, historico, pasta_de_saida):
    """GIF do perfil de temperatura evoluindo no tempo (0 a 60 s, com mais quadros no início)."""
    estacionaria = temperatura_estacionaria(posicoes, geracao_interna)
    # Quadros: a cada passo_de_exibicao_gif passos nos primeiros 10 s (a evolução é rápida);
    # depois, a cada 10 vezes mais passos.
    indice_10_s = indice_do_tempo(10.0, passo_de_tempo)
    quadros = list(range(0, indice_10_s, passo_de_exibicao_gif))
    quadros += list(range(indice_10_s, len(tempos), 10 * passo_de_exibicao_gif))
    # Garante que o último instante da simulação também vire quadro da animação
    if quadros[-1] != len(tempos) - 1:
        quadros.append(len(tempos) - 1)

    figura, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(em_mm(posicoes), estacionaria, "--", color="black", linewidth=1.5, label="regime permanente")
    linha, = ax.plot(em_mm(posicoes), historico[0], "o-", color=CORES[1], linewidth=ESPESSURA_LINHA,
                     markersize=4, label="numérico")
    titulo = ax.set_title("")
    ax.set_xlabel("posição a partir do centro [mm]")
    ax.set_ylabel("temperatura [°C]")
    ax.set_ylim(temperatura_inicial - 20.0, estacionaria[0] + 40.0)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right")
    figura.tight_layout()

    def atualizar(indice_do_quadro):
        i = quadros[indice_do_quadro]
        linha.set_ydata(historico[i])
        titulo.set_text(f"UO$_2$ com geração: t = {tempos[i]:.1f} s")
        return linha, titulo

    filme = FuncAnimation(figura, atualizar, frames=len(quadros), blit=False)
    filme.save(os.path.join(pasta_de_saida, "evolucao_temperatura.gif"), writer=PillowWriter(fps=12), dpi=80)
    plt.close(figura)


def main():
    """Gera as figuras e a animação."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    posicoes, tempos, historico = simular(geracao_interna, temperatura_inicial, numero_de_nos,
                                          passo_de_tempo, tempo_total)
    figura_validacao(pasta_de_saida)
    figura_perfis(posicoes, tempos, historico, pasta_de_saida)
    figura_campo(posicoes, tempos, historico, pasta_de_saida)
    figura_ordens(pasta_de_saida)
    animacao(posicoes, tempos, historico, pasta_de_saida)


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
