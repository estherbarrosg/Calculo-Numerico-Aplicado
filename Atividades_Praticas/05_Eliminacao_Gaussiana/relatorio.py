"""
relatorio.py

Função auxiliar para imprimir um relatório no console e salvá-lo em outputs/.

Função para uso externo:
    imprimir_e_salvar(...)
"""

import os  # biblioteca padrão do Python, usada só para montar o caminho da pasta outputs


def imprimir_e_salvar(linhas, nome_arquivo):
    """
    Imprime o relatório no console e salva o mesmo texto em outputs/, ao lado
    deste arquivo, não importa de qual pasta o programa foi executado.

    Entradas:
        linhas       : lista de strings (uma por linha do relatório)
        nome_arquivo : nome do arquivo de saída, por exemplo "resultados.txt"
    """
    texto = "\n".join(linhas)
    print(texto)

    pasta_do_script = os.path.dirname(os.path.abspath(__file__))
    pasta_de_saida = os.path.join(pasta_do_script, "outputs")
    os.makedirs(pasta_de_saida, exist_ok=True)  # cria a pasta se ela não existir
    with open(os.path.join(pasta_de_saida, nome_arquivo), "w", encoding="utf-8") as arquivo:
        arquivo.write(texto + "\n")
