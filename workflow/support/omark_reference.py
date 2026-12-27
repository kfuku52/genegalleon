"""Choose the OMArk minimum species count from the OMAmer reference tree."""


def common_ancestor(database, clades):
    from omamer.database import Database

    db = Database(str(database))
    try:
        taxonomy = db._db_Taxonomy[:]
    finally:
        db.close()

    # ParentOff points to another row, not to an NCBI taxon ID. Species
    # offsets start at zero and internal nodes have no species (-1).
    parents = [int(row["ParentOff"]) for row in taxonomy]

    def lineage(index):
        path = []
        while index != -1:
            if not 0 <= index < len(parents) or index in path:
                raise ValueError("Invalid parent chain in OMAmer taxonomy")
            path.append(index)
            index = parents[index]
        return path

    paths = {}
    for index, row in enumerate(taxonomy):
        name = row["ID"].decode("utf-8")
        if name in clades:
            if name in paths:
                raise ValueError(f"Ambiguous OMArk clade in OMAmer taxonomy: {name}")
            paths[name] = lineage(index)
    missing = clades - paths.keys()
    if missing:
        raise ValueError(f"OMArk clades absent from OMAmer taxonomy: {sorted(missing)}")
    first, *others = paths.values()
    common = set(first).intersection(*others)
    if not common:
        raise ValueError("No common ancestor for OMArk clades in OMAmer taxonomy")
    ancestor = next(index for index in first if index in common)
    count = sum(ancestor in lineage(i) for i, row in enumerate(taxonomy) if int(row["SpeOff"]) >= 0)
    if count < 1:
        raise ValueError("OMArk common ancestor has no reference species")
    return taxonomy[ancestor]["ID"].decode("utf-8"), count
