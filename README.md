<p align="center">
  <img src="assets/marca/gravitree-icono.svg" alt="Logo de GraviTree" width="120">
</p>

# GraviTree

GraviTree simula cómo se atraen por gravedad entre 20 000 y 200 000 partículas. En vez de sumar todos los pares (O(N²)), organiza el espacio en un octree y trata los grupos lejanos como una sola masa, el algoritmo de Barnes-Hut (O(N log N)). El mismo algoritmo base, con el árbol ordenado por códigos de Morton y recorrido sin recursión, se implementa en cinco versiones paralelas: Python con multiprocessing, MPI, C con OpenMP, C con pthreads y CUDA en Google Colab. Cada versión se verifica contra la suma directa y por conservación de la energía.

## Versiones

| Versión | Tecnología | Parte de | Carpeta |
| --- | --- | --- | --- |
| v1 | Python + multiprocessing | `base_python` | `python/gravitree/versiones/v1_multiprocessing/` |
| v2 | Python + MPI (mpi4py) | `base_python` | `python/gravitree/versiones/v2_mpi/` |
| v3 | C + OpenMP | `base_c` | `c/src/versiones/v3_openmp.c` |
| v4 | C + pthreads | `base_c` | `c/src/versiones/v4_pthreads.c` |
| v5 | CUDA (Google Colab) | `base_c` traducido | `cuda/` |

Contrato común y algoritmo: [docs/ALGORITMO.md](docs/ALGORITMO.md). Capas y puerto `Motor`: [docs/ARQUITECTURA.md](docs/ARQUITECTURA.md).

## Instalación

Todas las plataformas usan conda para Python y el MPI del sistema para mpi4py.

### macOS

```bash
xcode-select --install            # clang y make
brew install gcc open-mpi         # gcc-16 (OpenMP) y MPI
# Instalar Miniconda: https://docs.conda.io/en/latest/miniconda.html
```

### Ubuntu

```bash
sudo apt update
sudo apt install build-essential libopenmpi-dev openmpi-bin
# Instalar Miniconda: https://docs.conda.io/en/latest/miniconda.html
```

### Windows con WSL2

Dentro de la terminal de Ubuntu en WSL2, los mismos pasos de Ubuntu. Clonar el repositorio dentro de `~` (sistema de archivos de Linux), no en `/mnt/c`, porque allí la compilación es mucho más lenta.

### Entorno y verificación (las tres plataformas)

```bash
git clone https://github.com/NaghellyMoreno/GraviTree.git gravitree && cd gravitree
conda env create -f environment.yml
conda activate gravitree
env MPICC=$(which mpicc) pip install --no-cache-dir mpi4py
make test
```

`make py` escribe en `build/py/` los ejecutables de las versiones de Python. El de v2 MPI, `build/py/gravitree_mpi`, lanza `mpirun` con las opciones de `MPIRUN_OPCIONES`, que por defecto es `--oversubscribe` (Open MPI, para poder lanzar más procesos que núcleos). Con MPICH, que no tiene esa opción, se deja vacía: `make py MPIRUN_OPCIONES=` (o `MPIRUN_OPCIONES= make test` para las pruebas de v2).

## Autoras

Karen Moreno y Camila Giraldo · Programación Concurrente y Distribuida · Universidad de Caldas · 2026-2

Licencia MIT.
