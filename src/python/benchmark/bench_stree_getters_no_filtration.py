import numpy as np
from gudhi import SimplexTree
import itertools
from timeit import default_timer as timer
from datetime import timedelta

NB_VERTICES = 1000
edges = np.transpose(np.triu_indices(NB_VERTICES,1))
np.random.shuffle(edges)

PERCENT = 0.15
NB_EDGES = int(PERCENT*len(edges))
edges = edges[:NB_EDGES]

FILT_MAX = 100.
filtrations = np.random.rand(NB_EDGES) * FILT_MAX

st = SimplexTree()
st.insert_batch(np.transpose(edges), filtrations)

MAX_DIM = 10
st.expansion(MAX_DIM)

# get_skeleton
for dim in range(st.dimension()):
    start = timer()
    sk = list(st.get_skeleton(dim))
    print(f"get_skeleton({dim=}) - {len(sk)=} - {timedelta(seconds=timer()-start)}")
    start = timer()
    sk = list(st.get_skeleton(dim, with_filtration_values=False))
    print(f"get_skeleton({dim=}, no_filt) - {len(sk)=} - {timedelta(seconds=timer()-start)}")

# get_simplices_by_dimension
for dim in range(st.dimension()):
    start = timer()
    sk = list(st.get_simplices_by_dimension(dim))
    print(f"get_simplices_by_dimension({dim=}) - {len(sk)=} - {timedelta(seconds=timer()-start)}")
    start = timer()
    sk = list(st.get_simplices_by_dimension(dim, with_filtration_values=False))
    print(f"get_simplices_by_dimension({dim=}, no_filt) - {len(sk)=} - {timedelta(seconds=timer()-start)}")

# get_simplices
start = timer()
sk = list(st.get_simplices())
print(f"get_simplices() - {len(sk)=} - {timedelta(seconds=timer()-start)}")
start = timer()
sk = list(st.get_simplices(with_filtration_values=False))
print(f"get_simplices(no_filt) - {len(sk)=} - {timedelta(seconds=timer()-start)}")

# get_boundaries
simplices = list(st.get_simplices_by_dimension(4, with_filtration_values=False))
simplices = simplices[:100]

nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(st.get_boundaries(spx))
    nb_cof = nb_cof + len(cof)

print(f"get_boundaries(simplices) - {nb_cof=} - {timedelta(seconds=timer()-start)}")

nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(st.get_boundaries(spx, with_filtration_values=False))
    nb_cof = nb_cof + len(cof)

print(f"get_boundaries(simplices, no_filt) - {nb_cof=} - {timedelta(seconds=timer()-start)}")

nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(itertools.combinations(spx, len(spx)-1))
    nb_cof = nb_cof + len(cof)

print(f"itertools.combinations(simplices) - {nb_cof=} - {timedelta(seconds=timer()-start)}")


# get_cofaces
simplices = list(st.get_simplices_by_dimension(1, with_filtration_values=False))
simplices = simplices[:100]

nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(st.get_cofaces(spx, 0))
    nb_cof = nb_cof + len(cof)

print(f"get_cofaces(simplices, 0) - {nb_cof=} - {timedelta(seconds=timer()-start)}")

nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(st.get_cofaces(spx, 0, with_filtration_values=False))
    nb_cof = nb_cof + len(cof)

print(f"get_cofaces(simplices, 0, no_filt) - {nb_cof=} - {timedelta(seconds=timer()-start)}")

# get_star
nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(st.get_star(spx))
    nb_cof = nb_cof + len(cof)

print(f"get_star(simplices) - {nb_cof=} - {timedelta(seconds=timer()-start)}")

nb_cof = 0
start = timer()
for spx in simplices:
    cof = list(st.get_star(spx, with_filtration_values=False))
    nb_cof = nb_cof + len(cof)

print(f"get_star(simplices, no_filt) - {nb_cof=} - {timedelta(seconds=timer()-start)}")
