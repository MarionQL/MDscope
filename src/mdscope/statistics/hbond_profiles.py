"""Frame-denominated, descriptive protein H-bond products from persisted events."""

import numpy as np
import pandas as pd

ATOMS = ["donor", "hydrogen", "acceptor", "interaction_class"]
PAIR = ["residue_1", "residue_2", "scope"]


def alpha_contacts(donor_index, acceptor_index, donor_name, acceptor_name, sequence):
    """Classify N(i) to O(i−4), respecting all intervening topology positions."""
    chain_by_index = sequence.set_index("topology_residue_index").chain.to_dict()
    alpha_donors = {
        idx for idx, chain in chain_by_index.items()
        if chain != "?" and all(chain_by_index.get(idx - step) == chain for step in range(1, 5))
    }
    return (donor_name.eq("N") & acceptor_name.eq("O") & donor_index.isin(alpha_donors)
            & donor_index.sub(acceptor_index).eq(4))


def hbond_profiles(events, counts, sequence):
    """Measure any-event occupancy and mean atomic multiplicity on the full grid.

    The saved DSSP axis identifies protein residues and sequence offsets.
    Products are sparse. The separately saved protein scope and static roles
    establish membership and eligibility of union candidates.
    """
    times = counts.time_ps.to_numpy(float)
    if not len(times) or not np.isfinite(times).all() or (np.diff(times) <= 0).any():
        raise ValueError("Invalid H-bond sampled frame grid")
    events = events[["time_ps", *ATOMS]].drop_duplicates().copy()
    if events.isna().any().any() or not events.time_ps.isin(times).all():
        raise ValueError("Invalid H-bond identity or event outside sampled frame grid")
    totals = events.groupby("time_ps").size().reindex(times, fill_value=0)
    if not np.array_equal(totals, counts.hydrogen_bond_total_count):
        raise ValueError("H-bond event and sampled-frame counts disagree")
    axis = sequence.set_index("residue")
    for role in ("donor", "acceptor"):
        labels = events[role].str.rsplit(":", n=1)
        events[f"{role}_residue"] = labels.str[0]
        events[f"{role}_name"] = labels.str[1]
    if not (events.donor_residue.isin(axis.index) & events.acceptor_residue.isin(axis.index)).all():
        raise ValueError("Observed H-bond outside saved protein residue axis")
    donor_chain = events.donor_residue.map(axis.chain)
    acceptor_chain = events.acceptor_residue.map(axis.chain)
    known = donor_chain.ne("?") & acceptor_chain.ne("?")
    same = donor_chain.eq(acceptor_chain)
    expected = np.where(same.to_numpy(dtype=bool), "intra_" + donor_chain, "interchain")
    if (known & events.interaction_class.ne(expected)).any():
        raise ValueError("H-bond class disagrees with saved residue identities")
    events["scope"] = np.select([(~known).to_numpy(dtype=bool), same.to_numpy(dtype=bool)],
                                ["unknown", "intrachain"], default="interchain")
    donor_first = events.donor_residue.le(events.acceptor_residue)
    events["residue_1"] = events.donor_residue.where(donor_first, events.acceptor_residue)
    events["residue_2"] = events.acceptor_residue.where(donor_first, events.donor_residue)
    donor_backbone = events.donor_name.eq("N")
    acceptor_backbone = events.acceptor_name.isin(["O", "OXT", "OT1", "OT2"])
    events["chemistry"] = np.select(
        [(donor_backbone & acceptor_backbone).to_numpy(dtype=bool),
         (donor_backbone | acceptor_backbone).to_numpy(dtype=bool)],
        ["backbone_backbone", "backbone_side_chain"], default="side_chain_side_chain")
    events["alpha_i_to_i_minus_4"] = alpha_contacts(
        events.donor_residue.map(axis.topology_residue_index),
        events.acceptor_residue.map(axis.topology_residue_index),
        events.donor_name, events.acceptor_name, sequence)

    def summarize(table, keys):
        group = table.groupby(keys, sort=True)
        return (pd.DataFrame({"occupancy": group.time_ps.nunique() / len(times),
                              "mean_bonds": group.size() / len(times)})
                .reset_index().assign(n_frames=len(times)))

    events["category"] = np.select(
        [(~known).to_numpy(dtype=bool), (~same).to_numpy(dtype=bool),
         events.chemistry.eq("backbone_backbone").to_numpy(dtype=bool)],
        ["unknown", "interchain", "backbone"], default="side_chain_involved")
    participation = pd.concat([
        events.assign(residue=events.donor_residue),
        events.loc[events.donor_residue.ne(events.acceptor_residue)].assign(residue=events.acceptor_residue),
    ])
    return {
        "atomic": summarize(events, [*ATOMS, *PAIR, "chemistry", "alpha_i_to_i_minus_4"]),
        "pairs": summarize(events, PAIR),
        "pair_chemistry": summarize(events, [*PAIR, "chemistry"]),
        "participation": summarize(participation, ["residue", "category"]),
        "alpha": summarize(events.loc[events.alpha_i_to_i_minus_4], ["donor_residue"]),
    }


def eligible_zeros(products, atomic_candidates, sequence, n_frames, roles):
    """Fill observed-union identities only with actual persisted static roles.

    Do not enumerate all theoretical donor/acceptor pairs. Each role label
    must identify exactly one topology atom, including in event-free replicas.
    """
    atomic = products["atomic"]
    if not set(roles.role) <= {"donor", "acceptor"}:
        raise ValueError("Unknown saved H-bond role")
    donors = roles.loc[roles.role.eq("donor")]
    acceptors = roles.loc[roles.role.eq("acceptor")]
    labels = pd.concat([roles[["atom_index", "atom"]].rename(columns={"atom_index": "index", "atom": "label"}),
                        donors[["hydrogen_index", "hydrogen"]].rename(
                            columns={"hydrogen_index": "index", "hydrogen": "label"})]).drop_duplicates()
    if labels.isna().any().any() or labels.label.duplicated().any() or labels["index"].duplicated().any():
        raise ValueError("Ambiguous saved H-bond role identity")
    pairs = donors[["atom", "hydrogen"]].rename(columns={"atom": "donor"}).drop_duplicates()
    eligible = atomic_candidates.merge(pairs, on=["donor", "hydrogen"], how="inner")
    eligible = eligible.loc[eligible.acceptor.isin(acceptors.atom)]
    observed = atomic[["donor", "hydrogen"]].merge(pairs, on=["donor", "hydrogen"], how="left", indicator=True)
    if observed._merge.ne("both").any() or not atomic.acceptor.isin(acceptors.atom).all():
        raise ValueError("Observed H-bond outside attested static roles")
    eligible = eligible.assign(donor_residue=eligible.donor.str.rsplit(":", n=1).str[0],
                               acceptor_residue=eligible.acceptor.str.rsplit(":", n=1).str[0])
    # Rebuild alpha eligibility in this replica's saved topology order.
    axis = sequence.set_index("residue")
    if not (eligible.donor_residue.isin(axis.index) & eligible.acceptor_residue.isin(axis.index)).all():
        raise ValueError("Attested H-bond roles disagree with saved protein residue axis")
    eligible["alpha_i_to_i_minus_4"] = alpha_contacts(
        eligible.donor_residue.map(axis.topology_residue_index),
        eligible.acceptor_residue.map(axis.topology_residue_index),
        eligible.donor.str.rsplit(":", n=1).str[1],
        eligible.acceptor.str.rsplit(":", n=1).str[1], sequence)
    category = np.select(
        [eligible.scope.eq("unknown").to_numpy(dtype=bool),
         eligible.scope.eq("interchain").to_numpy(dtype=bool),
         eligible.chemistry.eq("backbone_backbone").to_numpy(dtype=bool)],
        ["unknown", "interchain", "backbone"], default="side_chain_involved")
    allowed = {
        "atomic": eligible[atomic.columns.difference(["occupancy", "mean_bonds", "n_frames"])],
        "pairs": eligible[PAIR],
        "alpha": eligible.loc[eligible.alpha_i_to_i_minus_4, ["donor_residue"]],
        "pair_chemistry": eligible[[*PAIR, "chemistry"]],
        "participation": pd.concat([
            pd.DataFrame({"residue": eligible.donor_residue, "category": category}),
            pd.DataFrame({"residue": eligible.acceptor_residue, "category": category}),
        ], ignore_index=True),
    }
    for name, identities in allowed.items():
        original = products[name]
        keys = list(identities.columns)
        joined = identities.drop_duplicates().merge(original[keys], on=keys, how="left", indicator=True)
        zeros = joined.loc[joined._merge.eq("left_only"), keys].assign(
            occupancy=0., mean_bonds=0., n_frames=n_frames)
        products[name] = pd.concat([original, zeros], ignore_index=True)
    return products
