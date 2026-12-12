"""
graficos.py

Gera a figura da atividade prática 06 e salva em outputs/:
    flexibilidade.png : mapa de cores da matriz de flexibilidade C e, ao lado, o
                        deslocamento de cada nó para uma força unitária aplicada
                        em cada um dos cinco nós (colunas de C)

Dependência: matplotlib (somente para gráficos, conforme o Manual de Boas Práticas).

Como executar (dentro da pasta 06_Inversao_Matricial_LU):
    python graficos.py
"""

import os

import matplotlib.pyplot as plt

from problema_molas import constantes_molas_5gdl, montar_matriz_rigidez
from decomposicao_lu import inversa_por_lu
# A tolerância vem do main.py, para que o gráfico use a mesma configuração.
from main import tolerancia_pivo


def main():
    """Calcula C e desenha a figura."""
    pasta_de_saida = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)

    matriz_c, _, _ = inversa_por_lu(montar_matriz_rigidez(constantes_molas_5gdl), tolerancia_pivo)
    n = len(matriz_c)

    # Converte C de m/N para mm/N, que dá números mais legíveis
    c_em_mm = [[valor * 1000.0 for valor in linha] for linha in matriz_c]
    nos = list(range(1, n + 1))

    figura, (eixo_mapa, eixo_colunas) = plt.subplots(1, 2, figsize=(11, 4.5))

    # Painel 1: mapa de cores de C
    imagem = eixo_mapa.imshow(c_em_mm, cmap="viridis")
    eixo_mapa.set_xticks(range(n))
    eixo_mapa.set_xticklabels(nos)
    eixo_mapa.set_yticks(range(n))
    eixo_mapa.set_yticklabels(nos)
    eixo_mapa.set_xlabel("j (nó onde a força é aplicada)")
    eixo_mapa.set_ylabel("i (nó cujo deslocamento é medido)")
    eixo_mapa.set_title(r"Matriz de flexibilidade $C_{ij}$ [mm/N]")
    figura.colorbar(imagem, ax=eixo_mapa)

    # Painel 2: coluna j de C = deslocamentos dos nós para força unitária no nó j
    for j in range(n):
        deslocamentos = [c_em_mm[i][j] for i in range(n)]
        eixo_colunas.plot(nos, deslocamentos, marker="o", label=f"força no nó {j + 1}")
    eixo_colunas.set_xticks(nos)
    eixo_colunas.set_xlabel("Nó i")
    eixo_colunas.set_ylabel("Deslocamento [mm] para 1 N")
    eixo_colunas.set_title("Colunas de C: resposta a uma força unitária")
    eixo_colunas.grid(True, alpha=0.3)
    eixo_colunas.legend(fontsize=8)

    figura.tight_layout()
    figura.savefig(os.path.join(pasta_de_saida, "flexibilidade.png"), dpi=150)
    plt.close(figura)

    print("Figura salva em outputs/: flexibilidade.png")


# Roda main() só quando o arquivo é executado diretamente (não quando é importado)
if __name__ == "__main__":
    main()
