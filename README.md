# nanoparticulas-adsorcao-H-geometrico

Script que gera as estruturas iniciais de adsorção de H nas nanopartículas pra rodar no VASP, sem usar o ACAT. Ele acha os sitios da superficie só pela geometria, coloca um H em cada sitio diferente e monta uma pasta pronta pra cada um.

## Como funciona

- procura todas as pastas `pristina` dentro da pasta dada
- a superficie e os vizinhos saem do POSCAR (estrutura ideal) e as posicoes do CONTCAR (estrutura relaxada). Atomo com menos de 11 vizinhos é de superficie
- sitios: atop, bridge, fcc, hcp (hollow de 3, separados pelo atomo de baixo) e hollow4
- dois sitios sao iguais se tiverem os mesmos elementos com o mesmo numero de vizinhos, ex: `fcc_Ti6Ti6Ti9`
- o H vai na normal do sitio, numa distancia H-metal igual a soma dos raios covalentes, mais 0.1 A no bridge, 0.2 no fcc/hcp e 0.3 no hollow4
- se algum outro atomo ficar mais perto do H que os do sitio, o sitio é descartado

Cada sitio vira uma pasta `ads/NNN_tipo_metais` com POSCAR, POTCAR (o da pristina + o do H), INCAR com o MAGMOM ajustado pro numero novo de atomos, KPOINTS, os jobs e o vdw_kernel.bindat. Também sai um `ads/sitios.csv` com as distancias usadas.

## Instalação

Precisa só de python 3 com numpy e ase:

```
pip install numpy ase
```

## Uso

A pasta dos POTCAR fica numa variavel de ambiente, assim nenhum caminho do computador fica no codigo:

```
export VASP_POTPAW=/caminho/para/potpaw_PBE
```

no Windows (PowerShell):

```
$env:VASP_POTPAW = "C:\caminho\para\potpaw_PBE"
```

Depois:

```
python gera_sitios_H.py nanoparticulas --base arquivos_base
```

onde `nanoparticulas` tem as NPs assim:

```
nanoparticulas/
  NPNb@Ti/116atm_2shel/pristina/{POSCAR,CONTCAR,POTCAR}
  ...
```

e `arquivos_base` tem INCAR, KPOINTS, job_c.sh, job_t.sh e vdw_kernel.bindat (os que faltarem sao ignorados).

Opções:

- `--pp` pasta dos POTCAR, se nao quiser usar a variavel
- `--extra` soma um valor (A) na distancia H-metal de todos os sitios
- `--fator` fator do corte de vizinhos (padrão 1.25 x a distancia tipica de primeiro vizinho)
- `--so-contcar` usa só o CONTCAR, se não tiver o POSCAR
- `--poscar` se a NP ainda nao tiver CONTCAR, coloca o H no POSCAR (estrutura nao relaxada, util pra gerar candidatas pro ML)
- `--forcar` escreve mesmo se a pasta `ads` da NP ja tiver sitios

## Obs

- a distancia inicial é só um chute, o VASP relaxa depois. Vale olhar no CONTCAR final se o H ficou no mesmo sitio da pasta
- o MAGMOM só é ajustado se estiver no formato `N*valor`, senão o script avisa
- nao coloque POTCAR no git (ja ta no .gitignore)
