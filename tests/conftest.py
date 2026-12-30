import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[1]
for sub in ("src/camada2", "src/camada1"):
    caminho = str(RAIZ / sub)
    if caminho not in sys.path:
        sys.path.insert(0, caminho)


def pytest_collection_modifyitems(items):
    """config/h3.yaml está publicado só em parte (ver README), e este teste compara o sha256 do arquivo inteiro."""
    import pytest
    for i in items:
        if i.name == "test_errata_p2_nao_aponta_para_o_dicionario_alterado":
            i.add_marker(pytest.mark.skip(reason="exige o config/h3.yaml completo, fora do escopo do artigo"))
