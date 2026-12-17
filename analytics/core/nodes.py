"""tfc_tools.analytics.core.nodes

Interchange nodes: groups of surveyed stops that are, on the ground, one place.

Lives in core rather than inside one analytic because more than one analysis
needs the same nodes and they must agree. The interchange hubs tool ranks them;
the corridor tool uses them to tell a feeder route (anchored on a major
interchange) from an independent one. If each tool built its own, the same stop
could be a hub in one report and not in the other, and the two would be
impossible to read side by side.

Why clustering is needed at all
-------------------------------
`transit_stops` records a stop as surveyed, so one physical interchange appears
once per route alignment passing through it — "Machinga Complex" occurs five
times at five slightly different coordinates in the West Bank export. Counted
raw, the city's principal terminal reads as seven routes when the true figure is
twelve, and every ranking below it is wrong too.

Two rules apply, in order:

1. A stop inside a terminal polygon, or within the clustering distance of one,
   belongs to that terminal.
2. Remaining stops group with any other stop within the clustering distance,
   transitively, so a chain of stops along a junction approach becomes one node.
"""

from __future__ import annotations

import pandas as pd


def metric_crs(gdf):
    """A metre-based CRS for the data's location.

    Buffering or measuring in degrees is wrong — a degree of longitude is
    about 111 km at the equator and shrinks towards the poles — so all
    distance work happens in the local UTM zone.
    """
    try:
        return gdf.estimate_utm_crs()
    except Exception:
        # Fall back to Web Mercator. Distances are inflated away from the
        # equator, but every city TfC works in is near it.
        return "EPSG:3857"

def build_nodes(ctx, stops, distance, use_terminals=True, warnings=None):
    """Group stops into interchange nodes, honouring terminals first.

    Returns (nodes, stop_points, member_lookup):
      nodes         one row per node: key, name, is_terminal, stop_count, lon, lat
      stop_points   the individual stops in a metric CRS, tagged with node_key
      member_lookup stop_id -> node_key, for joining service and demand on
    """
    import geopandas as gpd

    crs = metric_crs(stops)
    pts = stops.to_crs(crs).copy()
    pts["_row"] = range(len(pts))
    pts["node_key"] = None
    pts["node_name"] = pts.get("stop_name", pd.Series(dtype=str)).astype(str)
    pts["is_terminal"] = False

    distance = float(distance)

    # ---- rule one: terminals claim their stops -------------------------
    terminals = ctx.terminals if use_terminals else None
    if terminals is not None and len(terminals):
        term = terminals.to_crs(crs).copy()
        term["terminal_name"] = (term["name"].astype(str)
                                 if "name" in term.columns
                                 else term.index.astype(str))
        # Buffer so a stop just outside the polygon edge still belongs.
        term["geometry"] = term.geometry.buffer(distance)
        joined = gpd.sjoin(pts, term[["terminal_name", "geometry"]],
                           how="left", predicate="within")
        # A stop can fall inside two overlapping buffered terminals; keep
        # the first match so one stop is never counted at two nodes.
        joined = joined[~joined.index.duplicated(keep="first")]
        claimed = joined["terminal_name"].notna()
        pts.loc[claimed.values, "node_key"] = (
            "T::" + joined.loc[claimed, "terminal_name"].astype(str)).values
        pts.loc[claimed.values, "node_name"] = \
            joined.loc[claimed, "terminal_name"].astype(str).values
        pts.loc[claimed.values, "is_terminal"] = True
        if claimed.any():
            ctx.log(
                f"{int(claimed.sum()):,} stops assigned to "
                f"{joined.loc[claimed, 'terminal_name'].nunique()} terminals."
            )
    else:
        if use_terminals:
            (warnings if warnings is not None else []).append(
                "No terminal polygons are present in this source, so "
                "interchange nodes were built from stop proximity alone."
            )

    # ---- rule two: cluster the remainder by proximity -------------------
    rest = pts[pts["node_key"].isna()].copy()
    if len(rest) and distance <= 0:
        # No merging: every remaining stop is its own node.
        pts.loc[rest.index, "node_key"] = (
            "C::" + rest["_row"].astype(str)).values
    elif len(rest):
        labels = cluster_points(rest, distance)
        rest["_cluster"] = labels
        # Name each cluster after its most common stop name, which is what
        # a reader will recognise.
        names = (rest.groupby("_cluster")["node_name"]
                 .agg(lambda s: s.value_counts().index[0]))
        pts.loc[rest.index, "node_key"] = (
            "C::" + rest["_cluster"].astype(str)).values
        pts.loc[rest.index, "node_name"] = \
            rest["_cluster"].map(names).values

    merged = int(len(pts) - pts["node_key"].nunique())
    if merged > 0:
        ctx.log(
            f"{len(pts):,} stops clustered into "
            f"{pts['node_key'].nunique():,} interchange nodes at "
            f"{distance:g} m."
        )

    # ---- collapse to one row per node -----------------------------------
    agg = pts.groupby("node_key").agg(
        node_name=("node_name", "first"),
        is_terminal=("is_terminal", "any"),
        stop_count=("_row", "size"),
    ).reset_index()

    # Node position is the centroid of its member stops, back in WGS 84.
    centroids = pts.dissolve(by="node_key").centroid.to_crs(4326)
    agg["lon"] = agg["node_key"].map(centroids.x)
    agg["lat"] = agg["node_key"].map(centroids.y)

    # Keep the member stop ids so service and demand can be joined on.
    members = pts.groupby("node_key")["stop_id"].apply(list) \
        if "stop_id" in pts.columns else None
    agg["member_stop_ids"] = (agg["node_key"].map(members)
                              if members is not None else [[]] * len(agg))
    member_lookup = {}
    if members is not None:
        for key, ids in members.items():
            for sid in ids:
                member_lookup[str(sid)] = key
    return agg, pts, member_lookup


def cluster_points(points, distance: float):
    """Single-link clustering: stops within `distance` join the same node.

    Transitive by design — a line of stops each 80 m apart along a junction
    approach is one interchange, not four. Implemented with a union-find
    over the pairs returned by a spatial index, which avoids the O(n^2)
    distance matrix a naive version would build.
    """
    import geopandas as gpd

    n = len(points)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[rj] = ri

    # Buffer each point by half the distance; overlapping buffers mean the
    # points are within the full distance of one another.
    buffered = gpd.GeoDataFrame(
        {"i": range(n)},
        geometry=points.geometry.buffer(distance / 2.0).values,
        crs=points.crs,
    )
    pairs = gpd.sjoin(buffered, buffered, how="inner", predicate="intersects")
    for left, right in zip(pairs["i_left"], pairs["i_right"]):
        if left != right:
            union(int(left), int(right))

    return [find(i) for i in range(n)]
