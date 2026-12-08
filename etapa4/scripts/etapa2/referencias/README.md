# Execução independente de referência — D=1,2 mm

O arquivo `modelos/modelo_base.inp` é a geometria D=1,2 mm exportada na
Etapa 1. Para verificar a automação sem chamar `src/run_pipeline.py`, foi
executado manualmente no terminal:

```powershell
abaqus job=referencia_manual_D1p2 input=modelos\modelo_base.inp interactive ask_delete=OFF
abaqus python src\extrair_odb.py referencia_manual_D1p2.odb referencia_manual_D1p2.csv Conducao_Permanente
```

A execução ocorreu em 28/11/2026 no Abaqus Learning Edition 2026. O arquivo
`referencia_manual_D1p2.sta` registra a conclusão bem-sucedida, e
`referencia_manual_D1p2.csv` contém os dados extraídos do `.odb`. A entrada
usada tinha SHA-256:

`AC0B9094B6C2D9534ABF82655958EA01512D5941B1099F21656E0AB5B4FF5608`

O `.odb` dessa execução pode ser preservado localmente, mas não é necessário
para ler a comparação consolidada. O pipeline confere a referência apenas
quando `T_cold=573 K`, `T_hot=1073 K`, `fator_k=1` e há um caso D=1,2 mm.
