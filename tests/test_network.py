"""Configuration-space network: deduplication, discovery events, idempotency, integrity, diffs."""
import multiprocessing
import numpy as np
import pytest
from ase import Atoms
from ase.build import fcc111, add_adsorbate, bulk
from gg.diff import graph_diff, trajectory_diffs
from gg.identity import IdentityError
from gg.network import Network, NetworkError
from gg.selection import ensure_ids


def _slab():
    s = fcc111("Cu", (2, 2, 3), vacuum=6.0)
    ensure_ids(s)
    return s


def _with_O(site, slab=None):
    s = (slab or _slab()).copy()
    add_adsorbate(s, "O", 1.2, site)
    ensure_ids(s)
    return s


def test_layered_deduplication_keeps_geometric_isomers(tmp_path):
    net = Network(str(tmp_path / "n.sqlite"))
    base = _slab()
    fcc, hcp = _with_O("fcc", base), _with_O("hcp", base)
    a, new_a, _ = net.add_structure(fcc)
    b, new_b, _ = net.add_structure(hcp)
    assert new_a and new_b and a != b  # same quotient graph, different structures
    moved = fcc.copy()
    moved.positions += [0.4, -0.2, 0.0]
    moved.wrap()
    perm = np.random.default_rng(0).permutation(len(moved))
    c, new_c, mapping = net.add_structure(moved[perm])
    assert c == a and not new_c
    assert [int(x) for x in mapping] == perm.tolist()  # new atom k is stored atom perm[k]
    assert net.state(a)["n_discoveries"] == 2


def test_identity_metadata_does_not_affect_equivalence(tmp_path):
    net = Network(str(tmp_path / "n.sqlite"))
    a = _with_O("fcc")
    b = a.copy()
    b.arrays["gg_id"] = b.arrays["gg_id"][::-1].copy()
    b.info["gg_namespace"] = "other"
    assert net.add_structure(a)[0] == net.add_structure(b)[0]


def test_events_candidates_products_failures_and_idempotency(tmp_path):
    net = Network(str(tmp_path / "n.sqlite"))
    parent = _slab()
    p, _, _ = net.add_structure(parent, "initial")
    cand = _with_O("hcp", parent)
    relaxed = cand.copy()  # relaxation ended in a different site than proposed (identities kept)
    relaxed.positions[-1] = _with_O("fcc", parent).positions[-1]
    r1 = net.record_transformation(p, cand, relaxed, rule="add_O", energy=-1.0, calculator="EMT", accepted=True,
                                   key="run:0:1", parent_atoms=parent)
    assert r1["candidate"] != r1["product"]
    ev = net.event(r1["event"])
    assert ev["diff_candidate"]["composition_change"] == {"O": 1}
    assert ev["diff_product"]["formed"] or ev["diff_product"]["broken"]  # the O changed its Cu neighbours
    assert ev["correspondence"] == "persistent_id"
    again = net.record_transformation(p, cand, relaxed, rule="add_O", key="run:0:1")
    assert again["replayed"] and net.n_events() == 1  # crash replay inserts nothing
    r2 = net.record_transformation(p, cand.copy(), relaxed.copy(), rule="add_O", energy=-1.0, calculator="EMT",
                                   accepted=False)
    assert (r2["candidate"], r2["product"]) == (r1["candidate"], r1["product"]) and net.n_events() == 2
    f = net.record_transformation(p, None, rule="add_O", message="no site")
    assert f["kind"] == "failure" and net.event(f["event"])["candidate"] is None
    assert net.check() == []
    g = net.to_networkx()
    assert g.number_of_edges(p, r1["product"]) == 2  # multiple events between the same states


def test_policy_and_equivalence_are_fixed(tmp_path):
    path = str(tmp_path / "n.sqlite")
    Network(path, policy={"max_bond_ratio": 1.2}).close()
    with pytest.raises(NetworkError):
        Network(path, policy={"max_bond_ratio": 1.3})
    with pytest.raises(NetworkError):
        Network(path, equivalence={"method": "periodic_graph"})
    ro = Network(path, readonly=True)
    assert ro.policy.max_bond_ratio == 1.2 and ro.equivalence["method"] == "periodic_graph_geometry"


def test_check_detects_corruption(tmp_path):
    net = Network(str(tmp_path / "n.sqlite"))
    sid, _, _ = net.add_structure(_slab())
    net.db.execute("UPDATE structures SET fingerprint='x' WHERE id=?", (sid,))
    assert any("fingerprint" in p for p in net.check())


def _writer(path, k):
    net = Network(path)
    s = fcc111("Cu", (2, 2, 3), vacuum=6.0)
    for site in ("fcc", "hcp", "ontop"):
        a = s.copy()
        add_adsorbate(a, "O", 1.2, site)
        net.add_structure(a, run="mp", walker=str(k))
    net.close()


def test_concurrent_writers_do_not_duplicate_states(tmp_path):
    path = str(tmp_path / "n.sqlite")
    Network(path).close()
    ctx = multiprocessing.get_context("spawn")
    procs = [ctx.Process(target=_writer, args=(path, k)) for k in range(3)]
    for p in procs:
        p.start()
    for p in procs:
        p.join()
    net = Network(path)
    assert len(net) == 3 and sum(s["n_discoveries"] for s in net.states()) == 9 and net.check() == []


# ----------------------------------------------------------------------------- graph differences
def test_diff_ignores_wrapping_and_translation():
    a = bulk("Cu", "fcc", a=3.6, cubic=True).repeat(2)
    ensure_ids(a)
    b = a.copy()
    b.positions += [1.0, 0.3, -2.0]
    b.wrap()
    d = graph_diff(a, b)
    assert d.empty and d.displacement["max_without_translation"] < 1e-9


def test_diff_reports_chemistry_and_connectivity():
    s = _with_O("fcc")
    t = s.copy()
    t.positions[-1] += [1.2756, 0.7365, 0.0]  # fcc -> neighbouring hcp hollow
    d = graph_diff(s, t)
    assert d.formed and d.broken and not d.added and d.composition_change == {}
    u = s.copy()
    del u[-1]
    u.symbols[0] = "Zn"
    d = graph_diff(s, u)
    assert [x["element"] for x in d.removed] == ["O"] and d.substituted[0]["to"] == "Zn"
    assert d.composition_change == {"Cu": -1, "O": -1, "Zn": 1} and d.broken_removed_atoms
    assert d.to_dict()["version"] == "gd-1"


def test_diff_detects_periodic_image_change():
    # A-B bonded through two images (n = 0 and n = -a); moving B breaks one image bond only
    chain = Atoms("Cu2", positions=[[0, 0, 0], [1.5, 0, 0]], cell=[3, 10, 10], pbc=[True, False, False])
    ensure_ids(chain)
    pol = {"max_bond": 1.6, "max_bond_ratio": 0}
    moved = chain.copy()
    moved.positions[1] = [1.2, 0, 0]
    d = graph_diff(chain, moved, policy=pol)
    assert len(d.image_changes) == 1 and not d.formed and not d.broken
    assert d.image_changes[0]["change"] == "broken" and d.image_changes[0]["n"] == [-1, 0, 0]
    wrapped = chain.copy()
    wrapped.positions[1] -= wrapped.cell[0]  # another representative: no change at all
    assert graph_diff(chain, wrapped, policy=pol).empty


def test_diff_requires_reliable_correspondence():
    a, b = _slab(), _slab()  # independent namespaces
    with pytest.raises(IdentityError):
        graph_diff(a, b)
    assert graph_diff(a, b, mapping=np.arange(len(b))).correspondence == "verified"
    frames = trajectory_diffs([a, a.copy(), a.copy()])
    assert len(frames) == 2 and all(f.empty for f in frames)
