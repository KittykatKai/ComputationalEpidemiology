"""
Make a pixel-art road grid with an EXACT number of road pixels.

Two ways in:
  A) You have a city map (e.g. OpenStreetMap roads) -> rasterize it,
     then keep the "best" N pixels while staying connected.
  B) You only have a city centre (and maybe some towns) -> grow
     roads outward until you've placed exactly N pixels.

Both return a 2D numpy array: 1 = road, 0 = not road.
"""
import heapq
import numpy as np

NEIGHBOURS = [(-1, 0), (1, 0), (0, -1), (0, 1)]  # 4-connected: no diagonal roads


# ---------------------------------------------------------------------------
# A) Trim a real road map down to N pixels
# ---------------------------------------------------------------------------
def trim_road_map(importance, start, n_pixels):
    """
    importance : 2D array, 0 = no road, bigger = more important road
                 (e.g. motorway=5, primary=4, secondary=3, residential=1)
    start      : (row, col) of the city centre (must be on a road)
    n_pixels   : how many road pixels you want in the end

    Best-first growth: always add the most important road pixel that
    touches what we already have. Result is connected and has exactly
    n_pixels (or fewer if the map doesn't have that many road pixels).
    """
    h, w = importance.shape
    out = np.zeros((h, w), dtype=np.uint8)
    # heapq pops the SMALLEST item, so store -importance to get the biggest.
    # Tie-break on distance from centre so growth stays compact.
    frontier = [(-importance[start], 0, start)]
    seen = {start}
    placed = 0
    while frontier and placed < n_pixels:
        _, dist, (r, c) = heapq.heappop(frontier)
        out[r, c] = 1
        placed += 1
        for dr, dc in NEIGHBOURS:
            rr, cc = r + dr, c + dc
            if 0 <= rr < h and 0 <= cc < w and (rr, cc) not in seen and importance[rr, cc] > 0:
                seen.add((rr, cc))
                heapq.heappush(frontier, (-importance[rr, cc], dist + 1, (rr, cc)))
    return out


def rasterize_osm(place, size=64):
    """
    Optional: build an importance grid from OpenStreetMap.
    Needs `pip install osmnx` and internet. Returns (importance, centre).
    """
    import osmnx as ox
    rank = {"motorway": 5, "trunk": 5, "primary": 4, "secondary": 3,
            "tertiary": 2, "residential": 1, "unclassified": 1}
    G = ox.graph_from_place(place, network_type="drive")
    edges = ox.graph_to_gdfs(G, nodes=False)
    minx, miny, maxx, maxy = edges.total_bounds
    imp = np.zeros((size, size))

    def to_px(x, y):
        col = int((x - minx) / (maxx - minx) * (size - 1))
        row = int((maxy - y) / (maxy - miny) * (size - 1))
        return row, col

    for _, e in edges.iterrows():
        hw = e["highway"][0] if isinstance(e["highway"], list) else e["highway"]
        val = rank.get(hw, 1)
        pts = list(e.geometry.coords)
        for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
            for r, c in line_pixels(to_px(x0, y0), to_px(x1, y1)):
                imp[r, c] = max(imp[r, c], val)
    centre = to_px((minx + maxx) / 2, (miny + maxy) / 2)
    # snap the centre to the nearest road pixel
    rr, cc = np.nonzero(imp)
    i = np.argmin((rr - centre[0]) ** 2 + (cc - centre[1]) ** 2)
    return imp, (rr[i], cc[i])


def line_pixels(p0, p1):
    """4-connected pixel line from p0 to p1 (walks in L-ish staircase steps)."""
    (r0, c0), (r1, c1) = p0, p1
    pts = [(r0, c0)]
    while (r0, c0) != (r1, c1):
        # step along whichever axis is further from the target
        if abs(r1 - r0) >= abs(c1 - c0):
            r0 += np.sign(r1 - r0)
        else:
            c0 += np.sign(c1 - c0)
        pts.append((int(r0), int(c0)))
    return pts


# ---------------------------------------------------------------------------
# B) No map: grow roads outward from a centre until the budget is used up
# ---------------------------------------------------------------------------
def grow_roads(size, centre, n_pixels, p_turn=0.08, p_branch=0.06, seed=0):
    """
    Several "road builders" start at the centre, one per direction.
    Each step, every builder lays one pixel ahead of itself; sometimes it
    turns, sometimes it splits off a new builder. Stop at n_pixels.
    """
    rng = np.random.default_rng(seed)
    grid = np.zeros((size, size), dtype=np.uint8)
    grid[centre] = 1
    placed = 1
    builders = [(centre, d) for d in NEIGHBOURS]   # (position, direction)
    while placed < n_pixels and builders:
        new_builders = []
        for (r, c), (dr, dc) in builders:
            if placed >= n_pixels:
                break
            if rng.random() < p_turn:            # turn left or right
                dr, dc = (dc, -dr) if rng.random() < 0.5 else (-dc, dr)
            rr, cc = r + dr, c + dc
            if not (0 <= rr < size and 0 <= cc < size):
                continue                         # ran off the map: builder dies
            if grid[rr, cc] == 0:
                grid[rr, cc] = 1
                placed += 1
            new_builders.append(((rr, cc), (dr, dc)))
            if rng.random() < p_branch:          # spawn a side road
                side = (dc, -dr) if rng.random() < 0.5 else (-dc, dr)
                new_builders.append(((rr, cc), side))
        builders = new_builders
    return grid


# ---------------------------------------------------------------------------
# Demo
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import matplotlib.pyplot as plt

    SIZE, N = 48, 200
    centre = (SIZE // 2, SIZE // 2)

    # Fake "city map" for method A: a grid of residential streets,
    # two primary avenues and one ring road (swap in rasterize_osm()).
    imp = np.zeros((SIZE, SIZE))
    imp[::6, :] = 1
    imp[:, ::6] = 1
    imp[centre[0], :] = 4
    imp[:, centre[1]] = 4
    yy, xx = np.mgrid[:SIZE, :SIZE]
    ring = np.abs(np.hypot(yy - centre[0], xx - centre[1]) - 12) < 0.7
    imp[ring] = 3

    a = trim_road_map(imp, centre, N)
    b = grow_roads(SIZE, centre, N, seed=3)

    print("method A road pixels:", a.sum())
    print("method B road pixels:", b.sum())

    fig, ax = plt.subplots(1, 3, figsize=(12, 4.2))
    ax[0].imshow(imp, cmap="Greys", interpolation="nearest")
    ax[0].set_title("City map (darker = more important)")
    ax[1].imshow(a, cmap="Greys", interpolation="nearest")
    ax[1].set_title(f"A: trimmed to {a.sum()} px")
    ax[2].imshow(b, cmap="Greys", interpolation="nearest")
    ax[2].set_title(f"B: grown to {b.sum()} px")
    for x in ax:
        x.plot(centre[1], centre[0], "r+", ms=10)
        x.set_xticks([]); x.set_yticks([])
    plt.tight_layout()
    plt.savefig("road_grids.png", dpi=120)
