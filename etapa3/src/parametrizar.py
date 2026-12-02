"""Gera a célula térmica 2D parametrizada em diâmetro D e passo P.

As propriedades térmicas do Haynes 282 e a condição de condução permanente
seguem as Etapas 1 e 2: quatro furos alternados quentes e frios em célula
quadrada de lado L = 2*P, espessura de 1 mm e malha estruturada DC2D4.
"""

from math import cos, isfinite, pi, sin
from pathlib import Path


# Tabela k(T) exportada do modelo Abaqus da Etapa 1, em W/(mm K).
CONDUTIVIDADE = (
    (473, 0.0143011), (523, 0.0154198), (573, 0.0165118),
    (623, 0.0175771), (673, 0.0186158), (723, 0.0196278),
    (773, 0.0206131), (823, 0.0215717), (873, 0.0225037),
    (923, 0.0234089), (973, 0.0242875), (1023, 0.0251395),
    (1073, 0.0259647), (1123, 0.0267633), (1173, 0.0275352),
)
SETORES = 40
CAMADAS = 5


def _numero(valor):
    """Representa números decimais válidos no arquivo de entrada do Abaqus."""
    return format(valor, ".12g")


def _linhas_set(nome, rotulos):
    linhas = ["*Nset, nset=%s" % nome]
    for inicio in range(0, len(rotulos), 16):
        linhas.append(", ".join(str(n) for n in rotulos[inicio:inicio + 16]))
    return linhas


def construir_malha(params):
    """Constrói coordenadas, conectividade DC2D4 e sets nodais para (D, P)."""
    diametro = float(params["D"])
    passo = float(params.get("P", 2.0))
    t_cold = float(params.get("T_cold", 573.0))
    t_hot = float(params.get("T_hot", 1073.0))
    fator_k = float(params.get("fator_k", 1.0))

    if not all(isfinite(v) for v in (diametro, passo, t_cold, t_hot, fator_k)):
        raise ValueError("Todos os parâmetros devem ser finitos.")
    if not 0.6 <= diametro <= 1.4:
        raise ValueError("D deve ficar entre 0,6 e 1,4 mm.")
    if not 1.8 <= passo <= 2.4:
        raise ValueError("P deve ficar entre 1,8 e 2,4 mm.")
    parede = passo - diametro
    if parede < 0.3:
        raise ValueError("Espessura de parede t = P - D deve ser >= 0,30 mm.")
    if not 473 <= t_cold < t_hot <= 1173:
        raise ValueError("Exige-se 473 <= T_cold < T_hot <= 1173 K, faixa de k(T).")
    if fator_k <= 0:
        raise ValueError("fator_k deve ser positivo.")

    meio = passo / 2.0
    centros = (
        (meio, meio, "hot"),
        (3.0 * meio, meio, "cold"),
        (meio, 3.0 * meio, "cold"),
        (3.0 * meio, 3.0 * meio, "hot"),
    )

    raio = diametro / 2.0
    nos = []
    elementos = []
    indice_no = {}
    paredes = {"hot": [], "cold": []}

    def adicionar_no(x, y):
        chave = (round(x, 10), round(y, 10))
        if chave not in indice_no:
            indice_no[chave] = len(nos) + 1
            nos.append((x, y))
        return indice_no[chave]

    for cx, cy, lado in centros:
        aneis = []
        for camada in range(CAMADAS + 1):
            frac = float(camada) / CAMADAS
            anel = []
            for setor in range(SETORES):
                angulo = 2.0 * pi * setor / SETORES
                c, s = cos(angulo), sin(angulo)
                raio_quadrado = meio / max(abs(c), abs(s))
                distancia = raio + frac * (raio_quadrado - raio)
                anel.append(adicionar_no(cx + distancia * c,
                                        cy + distancia * s))
            aneis.append(anel)

        paredes[lado].extend(aneis[0])
        for camada in range(CAMADAS):
            interno, externo = aneis[camada], aneis[camada + 1]
            for setor in range(SETORES):
                prox = (setor + 1) % SETORES
                elementos.append((interno[setor], externo[setor],
                                  externo[prox], interno[prox]))

    if len(nos) > 1000:
        raise RuntimeError("A malha excede os 1000 nós da Learning Edition.")

    return {
        "D": diametro,
        "P": passo,
        "L": 2.0 * passo,
        "t": parede,
        "T_cold": t_cold,
        "T_hot": t_hot,
        "fator_k": fator_k,
        "nos": nos,
        "elementos": elementos,
        "hot_nodes": sorted(set(paredes["hot"])),
        "cold_nodes": sorted(set(paredes["cold"])),
    }


def gerar_inp(destino_path, params):
    """Cria uma malha DC2D4 e um job térmico para (D, P) em mm."""
    destino_path = Path(destino_path)
    malha = construir_malha(params)
    diametro = malha["D"]
    passo = malha["P"]
    lado = malha["L"]
    parede = malha["t"]
    t_cold = malha["T_cold"]
    t_hot = malha["T_hot"]
    fator_k = malha["fator_k"]
    nos = malha["nos"]
    elementos = malha["elementos"]

    linhas = [
        "*Heading",
        "** Célula %sx%s mm; D=%s mm; P=%s mm; t=%s mm" % (
            _numero(lado), _numero(lado),
            _numero(diametro), _numero(passo), _numero(parede)
        ),
        "** Coordenadas em mm, temperaturas em K, espessura 1 mm.",
        "*Node",
    ]
    for rotulo, (x, y) in enumerate(nos, 1):
        linhas.append("%d, %s, %s" % (rotulo, _numero(x), _numero(y)))
    linhas.append("*Element, type=DC2D4, elset=Solido")
    for rotulo, conectividade in enumerate(elementos, 1):
        linhas.append("%d, %s" % (rotulo, ", ".join(map(str, conectividade))))
    linhas.extend(_linhas_set("Hot_Walls", malha["hot_nodes"]))
    linhas.extend(_linhas_set("Cold_Walls", malha["cold_nodes"]))
    linhas.extend([
        "*Nset, nset=Solido, generate",
        "1, %d, 1" % len(nos),
        "*Solid Section, elset=Solido, material=Haynes282",
        "1.",
        "*Material, name=Haynes282",
        "*Conductivity",
    ])
    for temperatura, k in CONDUTIVIDADE:
        linhas.append("%s, %s" % (_numero(k * fator_k), _numero(temperatura)))
    linhas.extend([
        "*Density",
        "8.2e-06",
        "*Initial Conditions, type=TEMPERATURE",
        "Solido, %s" % _numero((t_hot + t_cold) / 2.0),
        "*Step, name=Conducao_Permanente, nlgeom=NO, amplitude=STEP",
        "*Heat Transfer, steady state, deltmx=0.",
        "1., 1., 1e-05, 1.",
        "*Controls, parameters=field, field=temperature",
        "0.0001, 0.0001",
        "*Boundary",
        "Cold_Walls, 11, 11, %s" % _numero(t_cold),
        "Hot_Walls, 11, 11, %s" % _numero(t_hot),
        "*Output, field, variable=PRESELECT",
        "*Output, history, frequency=0",
        "*End Step",
    ])
    destino_path.parent.mkdir(parents=True, exist_ok=True)
    destino_path.write_text("\n".join(linhas) + "\n", encoding="utf-8")
    return {
        "inp": destino_path,
        "nos": len(nos),
        "elementos": len(elementos),
        "malha": malha,
    }
