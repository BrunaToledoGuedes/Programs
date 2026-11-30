## Algoritmo de clusterização espectral

<p align="justify"> # Clusterização espectral — SCRAW e R-SCRAW

Este diretório contém a implementação do algoritmo de clusterização espectral associado ao mecanismo Restricted Access Window (RAW) em redes IEEE 802.11ah.

O programa `clusterizacaoEspectral.py` recebe informações de RSSI entre estações e a quantidade desejada de grupos RAW. A implementação realiza o processamento espectral e a divisão recursiva dos grupos. O código também contém rotinas de pós-processamento e geração de dados auxiliares.

> **Atenção sobre a reprodução:** esta pasta, isoladamente, não contém todos os arquivos referenciados pelo script de execução em lote. O arquivo `clusterizacaoEspectral.bat` chama `simulador.py` e `SimParser.py`, que estão na pasta `Simulador` do repositório. 

## Conteúdo

- `clusterizacaoEspectral.py`: implementação do algoritmo de clusterização espectral.
- `clusterizacaoEspectral.bat`: sequência de comandos de exemplo para gerar arquivos de entrada com o simulador, executar a clusterização e analisar a saída.
- `requirements.txt`: dependências Python identificadas pelos imports do programa. 

## Requisitos

As dependências de terceiros identificadas diretamente no código são:

- NumPy
- SciPy
- Matplotlib
- psutil
- scikit-learn
- Plotly (opcional; utilizado para geração de gráficos)


## Instalação das dependências

Recomenda-se criar um ambiente virtual para não interferir em outras instalações Python.

No Windows:

```bat
py -m venv .venv
.venv\Scripts\activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

No Linux ou macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

A instalação acima cobre as bibliotecas listadas em `requirements.txt`.

## Parâmetros do programa

O script `clusterizacaoEspectral.py` define os seguintes argumentos de linha de comando:

| Argumento | Descrição | Valor padrão |
|---|---|---:|
| `-n`, `--numberOfSTAs` | Número de estações (STAs) | 100 |
| `-g`, `--numberOfGroups` | Número de grupos RAW desejados | 1 |
| `-x`, `--RSSIX` | Parâmetro RSSIX | 0 |
| `-W`, `--scenarioWidth` | Largura do cenário em metros | 1000 |
| `-H`, `--scenarioHeight` | Altura do cenário em metros | 1000 |
| `-p`, `--power` | Arquivo com informações de potência/RSSI | nenhum |
| `-c`, `--coord` | Arquivo com coordenadas | nenhum |
| `-gf`, `--groupfile` | Arquivo de grupos | nenhum |

O código abre o arquivo informado por `-p` e espera registros separados por espaço contendo quatro campos: identificador do enlace, identificador da primeira estação, identificador da segunda estação e valor de potência/RSSI. Os identificadores das estações são convertidos para índices iniciados em zero durante a leitura da matriz.

## Execução

A forma geral indicada pela interface do programa é:

```bash
python clusterizacaoEspectral.py -n NUMERO_DE_STAS -g NUMERO_DE_GRUPOS -p ARQUIVO_RSSI -c ARQUIVO_COORDENADAS
```

Exemplo de chamada correspondente à configuração de 200 estações e 5 grupos presente no arquivo `.bat`:

```bash
python clusterizacaoEspectral.py -n 200 -g 5 -W 280 -H 280 -p power.txt -c coordinate.txt
```

Esse exemplo pressupõe que `power.txt` e `coordinate.txt` já tenham sido gerados e estejam no diretório de trabalho. 

## Fluxo descrito no arquivo de execução em lote

O arquivo `clusterizacaoEspectral.bat` contém quatro etapas:

1. Executa `simulador.py` para gerar arquivos de potência e coordenadas.
2. Executa `clusterizacaoEspectral.py` com 200 estações e 5 grupos.
3. Executa novamente o simulador usando um arquivo de grupos.
4. Executa `SimParser.py` para processar o log da simulação.

Os programas `simulador.py` e `SimParser.py` estão na pasta `Simulador` do repositório, não nesta pasta. Os caminhos e o diretório de trabalho do `.bat` precisam ser ajustados para que a sequência funcione quando iniciada a partir de outro diretório.

## Reprodução dos experimentos da tese

Para reproduzir os resultados, devem ser utilizados os mesmos arquivos de entrada, parâmetros, versões do interpretador e bibliotecas, configurações do simulador e número de repetições empregados nos experimentos originais.

## Repositório

Código-fonte: https://github.com/BrunaToledoGuedes/Programs



