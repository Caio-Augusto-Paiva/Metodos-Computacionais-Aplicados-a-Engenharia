# MAC034 — Etapa 2: automação do trocador de calor com furos

Este projeto automatiza a célula térmica 2D da Etapa 1. O parâmetro principal é
o diâmetro dos quatro furos, **D**, entre 0,6 e 1,4 mm. Para cada D, o Python
regenera geometria e malha, cria um arquivo de entrada `.inp`, executa o Abaqus,
lê o `.odb` e consolida os resultados em CSV e XLSX.

O [relatório das Etapas 1 e 2](../relatorio_trocador_etapas_1_e_2.docx)
descreve o método, as três simulações, a comparação com a execução de
referência e os limites da validação.

## Modelo e parâmetros

- Célula quadrada de 4 × 4 mm, com furos quentes em (1,1) e (3,3) mm e frios
  em (1,3) e (3,1) mm.
- Parede mínima entre furos vizinhos: `t = 2 − D` mm.
- Haynes 282 com a tabela `k(T)` da Etapa 1, em W/(mm·K).
- Condução permanente em seção 2D de espessura 1 mm; bordas externas
  adiabáticas por ausência de condição de contorno.
- Valores padrão: `T_cold=573 K`, `T_hot=1073 K`, `fator_k=1`.
- Malha estruturada de 800 elementos DC2D4 e 917 nós, dentro do limite de
  1000 nós da Learning Edition. A malha é refeita para cada diâmetro.

O arquivo `modelos/modelo_base.inp` foi preservado como referência da Etapa 1.
Ele representa **D=1,2 mm**, não o modelo-base de D=1,0 mm identificado no
relatório. A automação atual gera novos `.inp` e não lê esse arquivo legado.

## Execução

Requer Abaqus 2026 Learning Edition (ou edição compatível) e Python 3.9+ com
as bibliotecas de `requirements.txt`. Na pasta do projeto:

```powershell
python -m pip install -r requirements.txt
python src/run_pipeline.py
```

Se `abaqus.bat` não estiver no `PATH`, especifique o caminho:

```powershell
python src/run_pipeline.py --abaqus 'C:\Program Files\SIMULIA\Commands\abaqus.bat'
```

Por padrão, o programa executa **D=0,6; 1,0; 1,2 mm**. É possível escolher
três ou mais diâmetros distintos e outros parâmetros dentro da faixa de `k(T)`:

```powershell
python src/run_pipeline.py --diametros 0.8 1.0 1.2 --t-cold 573.5 --t-hot 1073 --fator-k 1
```

As simulações são isoladas em uma nova pasta por execução dentro de
`%TEMP%\mac034_simulacoes_abaqus`. Use `--sim-dir CAMINHO` para escolher outra
pasta (útil se o OneDrive bloquear arquivos `.odb`). Os resultados de entrega
ficam em `resultados/`, ou em `--resultados-dir CAMINHO`.

## Saídas e verificações

- `resultados/resultados_consolidados.csv` e `.xlsx`: uma linha por D, com
  parâmetros, tamanho da malha, temperaturas, HFL, reações térmicas das
  paredes quente e fria, taxa de calor por unidade de profundidade e erros.
- `resultados/casos/<id_da_execução>/*.csv`: extração individual de cada `.odb`.
- `resultados/validacao_termica.png`: q' e HFL máximo em função de D.
- `resultados/manifesto_execucao.json`: localização dos `.inp`, `.sta`, `.odb`
  e logs da execução correspondente.

O pipeline exige três geometrias distintas e verifica a conclusão registrada
em cada `.sta`, a presença dos campos `NT11`, `HFL` e `RFL11` no `.odb`, as
temperaturas de contorno, os sinais de entrada/saída de calor, o balanço
energético (até 0,01%) e o crescimento de q' com D. Com os parâmetros térmicos
padrão, compara q' com os cinco resultados da Etapa 1 e exige diferença de até
1% para os diâmetros disponíveis na referência.

Na execução de validação de 28/11/2026, as três análises terminaram com
sucesso e produziram os seguintes valores:

| D (mm) | q' automático (kW/m) | q' Etapa 1 (kW/m) | Diferença | Desbalanço |
| ---: | ---: | ---: | ---: | ---: |
| 0,6 | 35,8136 | 35,4678 | 0,975% | 0,000186% |
| 1,0 | 53,4098 | 53,1159 | 0,553% | 0,000185% |
| 1,2 | 67,0013 | 66,8409 | 0,240% | 0,000187% |

O caso D=1,2 mm também difere 0,240% da execução independente registrada em
`referencias/`. A diferença se deve principalmente à malha estruturada gerada
agora (917 nós e 800 elementos), que não é idêntica à malha livre da Etapa 1
(919 nós e 816 elementos). Um `.inp` com temperaturas decimais de 573,5 e
773,5 K passou pelo datacheck do Abaqus.

Para a seção de 1 mm, a soma de RFL11 da parede quente em W é numericamente
igual a `q_linha_kW_m` em kW/m. O relatório da Etapa 1 traz 35,4678; 53,1159;
66,8409 kW/m para D=0,6; 1,0; 1,2 mm. A coluna `erro_ref_pct` compara cada
simulação com esses jobs anteriores. A coluna `erro_manual_pct` compara D=1,2
mm com uma **execução independente**, iniciada manualmente no Abaqus a partir
de `modelos/modelo_base.inp`, sem usar o pipeline. O CSV extraído e o `.sta`
dessa execução estão em `referencias/`.

## Limites do modelo

O modelo considera somente condução no sólido, sem escoamento, convecção,
queda de pressão ou resistência estrutural. Assim, compara o efeito térmico
relativo dos diâmetros; não prevê o desempenho absoluto do trocador real.
