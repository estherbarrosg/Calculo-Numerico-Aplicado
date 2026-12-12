"""
graficos.py

Gera as figuras do PPC surpresa e salva em outputs/:
    mapas_temperatura.png : distribuição de temperatura para n = 5, 10 e 20
    erro_vs_malha.png     : erro na região central x espaçamento da malha, com
                            uma reta de referência de segunda ordem

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta PPC_Surpresa_Gauss_Seidel_Placa):
    python graficos.py
"""

import os

import matplotlib.pyplot as plt

from problema_placa import lado_placa, temperatura_borda_inferior, temperatura_demais_bordas
# A configuração e as funções de cálculo vêm do main.py, para que os gráficos
# usem exatamente os mesmos dados da simulação.
from main import valores_n, resolver_placa, erros_contra_solucao_analitica


def main():
    """Resolve a placa para cada malha e desenha as figuras."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    solucoes = {}
    # Resolve a placa para cada tamanho de malha
    for n in valores_n:
        solucoes[n] = resolver_placa(n)[0]

    # ------------------------------------------------------------------
    # Figura 1: mapas de temperatura
    # ------------------------------------------------------------------
    figura, eixos = plt.subplots(1, len(valores_n), figsize=(15, 4.5))
    # Um mapa de temperatura por malha, lado a lado
    for eixo, n in zip(eixos, valores_n):
        # Cada nó é desenhado como uma célula CENTRADA na sua posição real, por
        # isso o intervalo vai de -h/2 a L + h/2 (h = espaçamento da malha)
        meio_espacamento = lado_placa / (n + 1) / 2.0
        limites = [-meio_espacamento, lado_placa + meio_espacamento,
                   -meio_espacamento, lado_placa + meio_espacamento]
        # origin="lower" coloca a borda j = 0 (100 °C) na base do gráfico
        imagem = eixo.imshow(solucoes[n], origin="lower", cmap="jet", extent=limites,
                             vmin=temperatura_demais_bordas, vmax=temperatura_borda_inferior)
        eixo.set_title(f"n = {n}")
        eixo.set_xlabel("x [m]")
    eixos[0].set_ylabel("y [m]")
    barra = figura.colorbar(imagem, ax=list(eixos), fraction=0.02, pad=0.03)
    barra.set_label("Temperatura [°C]")
    figura.suptitle("Gauss-Seidel: condução de calor em uma placa 2D")
    figura.savefig(os.path.join(pasta_de_saida, "mapas_temperatura.png"), dpi=150)
    plt.close(figura)

    # ------------------------------------------------------------------
    # Figura 2: erro na região central x espaçamento h
    # ------------------------------------------------------------------
    espacamentos = [lado_placa / (n + 1) for n in valores_n]
    erros_centrais = [erros_contra_solucao_analitica(solucoes[n], n)[0] for n in valores_n]

    # Reta de segunda ordem (erro proporcional a h^2) passando pelo último ponto
    referencia = [erros_centrais[-1] * (h / espacamentos[-1]) ** 2 for h in espacamentos]

    plt.figure(figsize=(6, 4.5))
    plt.loglog(espacamentos, erros_centrais, "o-", label="erro na região central")
    plt.loglog(espacamentos, referencia, "--", color="gray", label=r"referência $\propto h^2$")
    plt.xlabel("Espaçamento da malha h [m]")
    plt.ylabel("Erro máximo na região central [°C]")
    plt.title("Convergência da discretização")
    plt.grid(True, which="both", alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(pasta_de_saida, "erro_vs_malha.png"), dpi=150)
    plt.close()

    print("Figuras salvas em outputs/: mapas_temperatura.png e erro_vs_malha.png")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
