"""Paper calculation backend, extracted from the corrected November 2026 core.

Active kernels and the timed calculate() call sequence are preserved. Unused
heatmap, sorting and experimental neighbor-search code/buffers are omitted.
Use Simulation rather than this module's process-global state. See data/provenance.json.
"""


import math
import warp as wp

wp.init()


DEVICE = "cuda"


D_CC = 1.42


INTERLAYER_DISTANCE = 3.35


BOND_RADIUS = 0.07


DEBUG_LATTICE_INDEX = False


DEBUG_LATTICE_LIMIT = 36


L_LATTICE_DRAW_MODE = 3


AA_BOUNDARY_MARGIN = 2.0 * D_CC


class GrapheneState:

    def __init__(self, shell_radius: int):
        self.shell_radius = shell_radius
        (self.n, self.atom_count, self.bond_count, self.row_count, self.max_atoms_per_row) = get_topology_sizes(shell_radius)
        self.base_positions = wp.empty(self.atom_count, dtype=wp.vec3, device=DEVICE)
        self.bottom_positions = wp.empty(self.atom_count, dtype=wp.vec3, device=DEVICE)
        self.top_positions = wp.empty(self.atom_count, dtype=wp.vec3, device=DEVICE)
        self.bonds = wp.empty(self.bond_count, dtype=wp.vec2i, device=DEVICE)
        self.bond_counter = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        self.bottom_bond_positions = wp.empty(self.bond_count, dtype=wp.vec3, device=DEVICE)
        self.bottom_bond_orientations = wp.empty(self.bond_count, dtype=wp.quath, device=DEVICE)
        self.bottom_bond_scales = wp.empty(self.bond_count, dtype=wp.vec3, device=DEVICE)
        self.top_atom_colors = wp.empty(self.atom_count, dtype=wp.vec3, device=DEVICE)
        self.top_bond_positions = wp.empty(self.bond_count, dtype=wp.vec3, device=DEVICE)
        self.top_bond_orientations = wp.empty(self.bond_count, dtype=wp.quath, device=DEVICE)
        self.top_bond_scales = wp.empty(self.bond_count, dtype=wp.vec3, device=DEVICE)
        self.raw_displacements = wp.empty(self.atom_count, dtype=wp.vec2, device=DEVICE)
        self.local_registry = wp.empty(self.atom_count, dtype=wp.vec2, device=DEVICE)
        self.stacking_types = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.d_aa = wp.empty(self.atom_count, dtype=wp.float32, device=DEVICE)
        self.d_ab = wp.empty(self.atom_count, dtype=wp.float32, device=DEVICE)
        self.d_ba = wp.empty(self.atom_count, dtype=wp.float32, device=DEVICE)
        self.aa_parent = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_cluster_min_d = wp.empty(self.atom_count, dtype=wp.float32, device=DEVICE)
        self.center_aa_cluster_size = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        self.aa_cluster_center_atom = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_center_indices = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_center_count = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        self.aa_is_valid = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_is_candidate = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_center_row_ids = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_lattice_col_ids = wp.empty(self.atom_count, dtype=wp.int32, device=DEVICE)
        self.aa_lattice_anchor = wp.zeros(1, dtype=wp.vec2, device=DEVICE)
        self.aa_lattice_anchor_id = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        half_x_for_index = 0.5 * math.sqrt(3.0) * D_CC * (2 * self.n - 1)
        half_y_for_index = 0.5 * (3 * self.n - 1) * D_CC
        r_bound = math.hypot(half_x_for_index, half_y_for_index)
        min_l_for_index = math.sqrt(3.0) * D_CC / (2.0 * math.sin(math.radians(15.0)))
        self.aa_lattice_col_offset = math.ceil((2.0 * r_bound + 3.0 * D_CC) / (0.5 * math.sqrt(3.0) * min_l_for_index)) + 3
        self.aa_lattice_row_offset = math.ceil((4.0 * r_bound + 6.0 * D_CC) / min_l_for_index) + 3
        self.aa_lattice_width = 2 * self.aa_lattice_col_offset + 1
        self.aa_lattice_height = 2 * self.aa_lattice_row_offset + 1
        self.aa_lattice_table = wp.empty(self.aa_lattice_width * self.aa_lattice_height, dtype=wp.int32, device=DEVICE)
        self.aa_lattice_collision_count = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        self.aa_lattice_oob_count = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        self.max_l_candidates = self.atom_count * 3
        self.l_atom_pairs = wp.empty(self.max_l_candidates, dtype=wp.vec2i, device=DEVICE)
        self.l_start_positions = wp.empty(self.max_l_candidates, dtype=wp.vec3, device=DEVICE)
        self.l_end_positions = wp.empty(self.max_l_candidates, dtype=wp.vec3, device=DEVICE)
        self.l_values = wp.empty(self.max_l_candidates, dtype=wp.float32, device=DEVICE)
        self.l_count = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        self.min_l = wp.empty(1, dtype=wp.float32, device=DEVICE)
        self.avg_l = wp.zeros(1, dtype=wp.float32, device=DEVICE)
        self.center_l_neighbor_count = wp.zeros(1, dtype=wp.int32, device=DEVICE)
        half_x = 0.5 * math.sqrt(3.0) * D_CC * (2 * self.n - 1)
        half_y = 0.5 * (3 * self.n - 1) * D_CC
        self.analysis_x_min = -half_x
        self.analysis_x_max = +half_x
        self.analysis_y_min = -half_y
        self.analysis_y_max = +half_y


class RuntimeState:
    def __init__(self):
        self.theta_deg = 0.0
        self.moire_period = float("inf")
        # OFF by default; the main viewport starts with solid-color layers.
        self.stacking_atom_colors_enabled = False


STATE = None
RUNTIME = RuntimeState()


def get_topology_sizes(shell_radius: int):
    if shell_radius < 0:
        raise ValueError("shell_radius must be non-negative")

    n = shell_radius + 1

    atom_count = 6 * n * n
    bond_count = 3 * n * (3 * n - 1)
    row_count = 4 * n
    max_atoms_per_row = 2 * n

    return (
        n,
        atom_count,
        bond_count,
        row_count,
        max_atoms_per_row,
    )


def create_graphene_state(shell_radius: int):
    global STATE

    STATE = GrapheneState(shell_radius)
    return STATE


@wp.func
def get_row_count(row: int, n: int):
    if row < 2 * n:
        return n + (row + 1) // 2

    mirror_row = 4 * n - 1 - row

    return n + (mirror_row + 1) // 2


@wp.func
def get_row_start(row: int, n: int, atom_count: int):
    if row < 2 * n:
        return row * n + (row * row) // 4

    mirror_row = 4 * n - 1 - row
    count = n + (mirror_row + 1) // 2
    mirror_start = mirror_row * n + (mirror_row * mirror_row) // 4

    return atom_count - (mirror_start + count)


@wp.func
def periodic_registry_distance(
    u: wp.vec2,
    target: wp.vec2,
    d_cc: float,
):
    a = wp.sqrt(3.0) * d_cc

    a1 = wp.vec2(a, 0.0)
    a2 = wp.vec2(0.5 * a, 1.5 * d_cc)

    # Registry-dependent periodic image search
    # AA: m={0,1}, n={0,1}
    # AB: m={0,1}, n={-1,0}
    # BA: m={0,1}, n={1,2}
    n_start = 0

    if target[1] > 0.0:
        n_start = -1
    elif target[1] < 0.0:
        n_start = 1

    min_d2 = 1.0e20

    for m in range(2):
        for j in range(2):
            n = n_start + j

            image = target + float(m) * a1 + float(n) * a2
            delta = u - image
            d2 = wp.dot(delta, delta)

            if d2 < min_d2:
                min_d2 = d2

    return wp.sqrt(min_d2)


@wp.kernel
def build_atom_positions(
    n: int,
    row_count: int,
    max_atoms_per_row: int,
    atom_count: int,
    d_cc: float,
    base_positions: wp.array(dtype=wp.vec3),
):
    tid = wp.tid()

    row = tid // max_atoms_per_row
    col = tid % max_atoms_per_row

    if row >= row_count:
        return

    count = get_row_count(row, n)

    if col >= count:
        return

    row_start = get_row_start(row, n, atom_count)
    atom_id = row_start + col

    # X
    x_index = float(col) - 0.5 * float(count - 1)
    x = wp.sqrt(3.0) * d_cc * x_index

    # Y
    top_row_y = 0.5 * float(3 * n - 1) * d_cc
    pair_index = row // 2

    if row % 2 == 0:
        y_offset = 1.5 * float(pair_index) * d_cc
    else:
        y_offset = (1.5 * float(pair_index) + 0.5) * d_cc

    y = top_row_y - y_offset

    base_positions[atom_id] = wp.vec3(x, y, 0.0)


@wp.kernel
def build_bonds(
    n: int,
    row_count: int,
    max_atoms_per_row: int,
    atom_count: int,
    bonds: wp.array(dtype=wp.vec2i),
    bond_counter: wp.array(dtype=wp.int32),
):
    tid = wp.tid()

    row = tid // max_atoms_per_row
    col = tid % max_atoms_per_row

    if row >= row_count - 1:
        return

    # Current row
    count_a = get_row_count(row, n)

    if col >= count_a:
        return

    start_a = get_row_start(row, n, atom_count)
    atom_a = start_a + col

    # Next row
    next_row = row + 1

    count_b = get_row_count(next_row, n)
    start_b = get_row_start(next_row, n, atom_count)

    # Long gap
    if row % 2 == 1:
        bond_id = wp.atomic_add(bond_counter, 0, 1)
        bonds[bond_id] = wp.vec2i(atom_a, start_b + col)

    # Short gap
    else:
        if count_b > count_a:
            bond_id = wp.atomic_add(bond_counter, 0, 1)
            bonds[bond_id] = wp.vec2i(atom_a, start_b + col)

            bond_id = wp.atomic_add(bond_counter, 0, 1)
            bonds[bond_id] = wp.vec2i(atom_a, start_b + col + 1)

        else:
            if col > 0:
                bond_id = wp.atomic_add(bond_counter, 0, 1)
                bonds[bond_id] = wp.vec2i(atom_a, start_b + col - 1)

            if col < count_b:
                bond_id = wp.atomic_add(bond_counter, 0, 1)
                bonds[bond_id] = wp.vec2i(atom_a, start_b + col)


@wp.kernel
def initialize_layers(
    base_positions: wp.array(dtype=wp.vec3),
    bottom_positions: wp.array(dtype=wp.vec3),
    top_positions: wp.array(dtype=wp.vec3),
    interlayer_distance: float,
):
    atom_id = wp.tid()

    p = base_positions[atom_id]

    bottom_positions[atom_id] = wp.vec3(
        p[0],
        p[1],
        0.0,
    )

    top_positions[atom_id] = wp.vec3(
        p[0],
        p[1],
        interlayer_distance,
    )


@wp.kernel
def transform_top(
    base_positions: wp.array(dtype=wp.vec3),
    top_positions: wp.array(dtype=wp.vec3),
    cos_theta: float,
    sin_theta: float,
    interlayer_distance: float,
):
    atom_id = wp.tid()

    p = base_positions[atom_id]

    x = cos_theta * p[0] - sin_theta * p[1]
    y = sin_theta * p[0] + cos_theta * p[1]

    top_positions[atom_id] = wp.vec3(
        x,
        y,
        interlayer_distance,
    )


@wp.kernel
def calculate_raw_displacement(
    bottom_positions: wp.array(dtype=wp.vec3),
    top_positions: wp.array(dtype=wp.vec3),
    raw_displacements: wp.array(dtype=wp.vec2),
):
    atom_id = wp.tid()

    bottom = bottom_positions[atom_id]
    top = top_positions[atom_id]

    raw_displacements[atom_id] = wp.vec2(
        top[0] - bottom[0],
        top[1] - bottom[1],
    )


@wp.kernel
def calculate_bond_transforms(
    atom_positions: wp.array(dtype=wp.vec3),
    bonds: wp.array(dtype=wp.vec2i),
    bond_positions: wp.array(dtype=wp.vec3),
    bond_orientations: wp.array(dtype=wp.quath),
    bond_scales: wp.array(dtype=wp.vec3),
):
    bond_id = wp.tid()

    bond = bonds[bond_id]

    p0 = atom_positions[bond[0]]
    p1 = atom_positions[bond[1]]

    delta = p1 - p0
    length = wp.length(delta)
    direction = delta / length

    # midpoint
    bond_positions[bond_id] = 0.5 * (p0 + p1)

    # USD Cylinder default axis = Z
    q = wp.quat_between_vectors(
        wp.vec3(0.0, 0.0, 1.0),
        direction,
    )

    bond_orientations[bond_id] = wp.quath(
        wp.float16(q[0]),
        wp.float16(q[1]),
        wp.float16(q[2]),
        wp.float16(q[3]),
    )

    # Cylinder prototype: radius=1, height=2
    bond_scales[bond_id] = wp.vec3(
        BOND_RADIUS,
        BOND_RADIUS,
        0.5 * length,
    )


@wp.kernel
def calculate_stacking(
    local_registry: wp.array(dtype=wp.vec2),
    d_aa: wp.array(dtype=wp.float32),
    d_ab: wp.array(dtype=wp.float32),
    d_ba: wp.array(dtype=wp.float32),
    stacking_types: wp.array(dtype=wp.int32),
    d_cc: float,
):
    atom_id = wp.tid()

    u = local_registry[atom_id]

    aa = wp.vec2(0.0, 0.0)
    ab = wp.vec2(0.0, d_cc)
    ba = wp.vec2(0.0, -d_cc)

    aa_dist = periodic_registry_distance(u, aa, d_cc)
    ab_dist = periodic_registry_distance(u, ab, d_cc)
    ba_dist = periodic_registry_distance(u, ba, d_cc)

    d_aa[atom_id] = aa_dist
    d_ab[atom_id] = ab_dist
    d_ba[atom_id] = ba_dist

    stacking = 0  # AA

    if ab_dist < aa_dist and ab_dist < ba_dist:
        stacking = 1  # AB

    if ba_dist < aa_dist and ba_dist < ab_dist:
        stacking = 2  # BA

    stacking_types[atom_id] = stacking


@wp.kernel
def calculate_stacking_colors(
    stacking_types: wp.array(dtype=wp.int32),
    colors: wp.array(dtype=wp.vec3),
):
    atom_id = wp.tid()

    stacking = stacking_types[atom_id]

    if stacking == 0:
        colors[atom_id] = wp.vec3(1.0, 1.0, 0.0)  # AA: yellow

    elif stacking == 1:
        colors[atom_id] = wp.vec3(0.0, 1.0, 1.0)  # AB: cyan

    else:
        colors[atom_id] = wp.vec3(1.0, 0.0, 1.0)  # BA: magenta


@wp.kernel
def fill_top_uniform_atom_colors(
    colors: wp.array(dtype=wp.vec3),
):
    """Main viewport default: all top-layer atoms use the original solid red."""
    atom_id = wp.tid()
    colors[atom_id] = wp.vec3(1.0, 0.2, 0.2)


@wp.func
def find_aa_root(
    parent: wp.array(dtype=wp.int32),
    atom_id: int,
):
    root = atom_id

    while parent[root] != root:
        root = parent[root]

    return root


@wp.kernel
def initialize_aa_union_find(
    stacking_types: wp.array(dtype=wp.int32),
    parent: wp.array(dtype=wp.int32),
):
    atom_id = wp.tid()

    # AA atom만 Union-Find에 포함
    if stacking_types[atom_id] == 0:
        parent[atom_id] = atom_id
    else:
        parent[atom_id] = -1


@wp.kernel
def union_aa_components(
    bonds: wp.array(dtype=wp.vec2i),
    parent: wp.array(dtype=wp.int32),
):
    bond_id = wp.tid()

    bond = bonds[bond_id]

    a = bond[0]
    b = bond[1]

    # 둘 중 하나라도 AA가 아니면
    # 같은 AA cluster로 묶지 않는다.
    if parent[a] < 0 or parent[b] < 0:
        return

    while True:

        root_a = find_aa_root(parent, a)
        root_b = find_aa_root(parent, b)

        # 이미 같은 cluster
        if root_a == root_b:
            return

        # 항상 큰 root를 작은 root 밑으로 붙인다.
        if root_a < root_b:
            low = root_a
            high = root_b
        else:
            low = root_b
            high = root_a

        old_parent = wp.atomic_cas(
            parent,
            high,
            high,
            low,
        )

        # 성공적으로 union
        if old_parent == high:
            return


@wp.kernel
def compress_aa_parents(
    parent: wp.array(dtype=wp.int32),
):
    atom_id = wp.tid()

    if parent[atom_id] < 0:
        return

    root = find_aa_root(
        parent,
        atom_id,
    )

    parent[atom_id] = root


@wp.kernel
def count_center_aa_cluster(
    parent: wp.array(dtype=wp.int32),
    center_indices: wp.array(dtype=wp.int32),
    anchor_id: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
    result: wp.array(dtype=wp.int32),
):
    atom_id = wp.tid()

    center = anchor_id[0]

    if center < 0 or center >= center_count[0]:
        return

    center_atom = center_indices[center]
    center_root = parent[center_atom]

    if center_root < 0:
        return

    if parent[atom_id] == center_root:
        wp.atomic_add(result, 0, 1)


@wp.kernel
def initialize_aa_cluster_reduction(
    cluster_min_d: wp.array(dtype=wp.float32),
    cluster_center_atom: wp.array(dtype=wp.int32),
):
    atom_id = wp.tid()

    cluster_min_d[atom_id] = 1.0e20
    cluster_center_atom[atom_id] = 2147483647


@wp.kernel
def reduce_aa_cluster_min_d(
    parent: wp.array(dtype=wp.int32),
    d_aa: wp.array(dtype=wp.float32),
    cluster_min_d: wp.array(dtype=wp.float32),
):
    atom_id = wp.tid()

    root = parent[atom_id]

    if root < 0:
        return

    wp.atomic_min(
        cluster_min_d,
        root,
        d_aa[atom_id],
    )


@wp.kernel
def select_aa_cluster_center(
    parent: wp.array(dtype=wp.int32),
    d_aa: wp.array(dtype=wp.float32),
    cluster_min_d: wp.array(dtype=wp.float32),
    cluster_center_atom: wp.array(dtype=wp.int32),
):
    atom_id = wp.tid()

    root = parent[atom_id]

    if root < 0:
        return

    # cluster 안에서 가장 작은 d_aa를 가지는
    # 실제 atom을 대표 center로 선택
    if d_aa[atom_id] == cluster_min_d[root]:

        # 동일 최소값 atom이 여러 개면
        # 가장 작은 atom index 하나만 사용
        wp.atomic_min(
            cluster_center_atom,
            root,
            atom_id,
        )


@wp.kernel
def compact_aa_cluster_centers(
    parent: wp.array(dtype=wp.int32),
    cluster_center_atom: wp.array(dtype=wp.int32),
    center_indices: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
):
    atom_id = wp.tid()

    # non-AA
    if parent[atom_id] < 0:
        return

    # cluster root만 처리
    if parent[atom_id] != atom_id:
        return

    center_atom = cluster_center_atom[atom_id]

    if center_atom == 2147483647:
        return

    out_id = wp.atomic_add(
        center_count,
        0,
        1,
    )

    center_indices[out_id] = center_atom


@wp.kernel
def find_aa_lattice_anchor(
    positions: wp.array(dtype=wp.vec3),
    center_indices: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
    anchor_xy: wp.array(dtype=wp.vec2),
    anchor_id: wp.array(dtype=wp.int32),
):
    # A single device thread picks a deterministic origin reference.
    # No CPU .numpy(), no special "center_id == 0" assumption.
    if wp.tid() != 0:
        return
    count = center_count[0]
    best_id = int(-1)
    best_d2 = float(1.0e20)
    for cid in range(count):
        p = positions[center_indices[cid]]
        d2 = p[0] * p[0] + p[1] * p[1]
        if d2 < best_d2:
            best_d2 = d2
            best_id = cid
    if best_id >= 0:
        p = positions[center_indices[best_id]]
        anchor_xy[0] = wp.vec2(p[0], p[1])
    else:
        anchor_xy[0] = wp.vec2(0.0, 0.0)
    anchor_id[0] = best_id


@wp.kernel
def assign_aa_center_row_ids(
    positions: wp.array(dtype=wp.vec3),
    center_indices: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
    origin_xy: wp.array(dtype=wp.vec2),
    cos_half_theta: float,
    sin_half_theta: float,
    moire_period: float,
    col_ids: wp.array(dtype=wp.int32),
    row_ids: wp.array(dtype=wp.int32),
):
    cid = wp.tid()
    if cid >= center_count[0]:
        return

    p = positions[center_indices[cid]]
    origin = origin_xy[0]
    dx = p[0] - origin[0]
    dy = p[1] - origin[1]

    # Rotate into the TRUE AA Moire lattice frame of (R_theta - I)^(-1).
    # This matters especially at high theta: physical "vertical" columns tilt.
    # u: column-right coordinate; v: vertical-down coordinate.
    u = cos_half_theta * dx - sin_half_theta * dy
    v = -sin_half_theta * dx - cos_half_theta * dy

    col_spacing = 0.8660254037844386 * moire_period
    col = int(wp.floor(u / col_spacing + 0.5))

    # The triangular lattice has staggered half-rows.
    # Only half-row indices with the SAME parity as column are allowed:
    # (col,row+2) = down, (col+1,row±1) = right diagonal neighbors.
    parity = int(0)
    if col % 2 != 0:
        parity = 1
    row = 2 * int(wp.floor(v / moire_period - 0.5 * float(parity) + 0.5)) + parity

    col_ids[cid] = col
    row_ids[cid] = row


@wp.kernel
def clear_aa_lattice_table(table: wp.array(dtype=wp.int32)):
    table[wp.tid()] = -1


@wp.kernel
def build_aa_lattice_table(
    center_count: wp.array(dtype=wp.int32),
    col_ids: wp.array(dtype=wp.int32),
    row_ids: wp.array(dtype=wp.int32),
    table: wp.array(dtype=wp.int32),
    width: int,
    height: int,
    col_offset: int,
    row_offset: int,
    collisions: wp.array(dtype=wp.int32),
    out_of_bounds: wp.array(dtype=wp.int32),
):
    cid = wp.tid()
    if cid >= center_count[0]:
        return
    gx = col_ids[cid] + col_offset
    gy = row_ids[cid] + row_offset
    if gx < 0 or gx >= width or gy < 0 or gy >= height:
        wp.atomic_add(out_of_bounds, 0, 1)
        return

    idx = gy * width + gx
    # No atomic overwrite of other center IDs: ambiguous slots are -2.
    old = wp.atomic_cas(table, idx, -1, cid)
    if old != -1:
        wp.atomic_exch(table, idx, -2)
        wp.atomic_add(collisions, 0, 1)


@wp.func
def emit_aa_lattice_edge(
    cid: int,
    target_col: int,
    target_row: int,
    center_count: wp.array(dtype=wp.int32),
    center_indices: wp.array(dtype=wp.int32),
    positions: wp.array(dtype=wp.vec3),
    is_valid: wp.array(dtype=wp.int32),
    table: wp.array(dtype=wp.int32),
    width: int,
    height: int,
    col_offset: int,
    row_offset: int,
    out_pairs: wp.array(dtype=wp.vec2i),
    out_start: wp.array(dtype=wp.vec3),
    out_end: wp.array(dtype=wp.vec3),
    out_values: wp.array(dtype=wp.float32),
    out_count: wp.array(dtype=wp.int32),
    max_edges: int,
):
    tx = target_col + col_offset
    ty = target_row + row_offset
    if tx < 0 or tx >= width or ty < 0 or ty >= height:
        return
    dst = table[ty * width + tx]
    # -1 = missing, -2 = ambiguous duplicate cell. NEVER bypass either.
    if dst < 0 or dst >= center_count[0] or dst == cid:
        return
    if is_valid[dst] != 1:
        return
    atom_a = center_indices[cid]
    atom_b = center_indices[dst]
    p = positions[atom_a]
    q = positions[atom_b]
    slot = wp.atomic_add(out_count, 0, 1)
    if slot >= max_edges:
        return
    out_pairs[slot] = wp.vec2i(atom_a, atom_b)
    out_start[slot] = p
    out_end[slot] = q
    out_values[slot] = 0.0  # Min/Avg(L) deferred, not inferred from display edges.


@wp.kernel
def build_aa_lattice_edges(
    positions: wp.array(dtype=wp.vec3),
    center_indices: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
    is_valid: wp.array(dtype=wp.int32),
    col_ids: wp.array(dtype=wp.int32),
    row_ids: wp.array(dtype=wp.int32),
    table: wp.array(dtype=wp.int32),
    width: int,
    height: int,
    col_offset: int,
    row_offset: int,
    out_pairs: wp.array(dtype=wp.vec2i),
    out_start: wp.array(dtype=wp.vec3),
    out_end: wp.array(dtype=wp.vec3),
    out_values: wp.array(dtype=wp.float32),
    out_count: wp.array(dtype=wp.int32),
    max_edges: int,
    draw_mode: int,
):
    cid = wp.tid()
    if cid >= center_count[0] or is_valid[cid] != 1:
        return
    col = col_ids[cid]
    row = row_ids[cid]
    gx = col + col_offset
    gy = row + row_offset
    if gx < 0 or gx >= width or gy < 0 or gy >= height:
        return
    # A source with duplicate logical coordinates is not safe either.
    if table[gy * width + gx] != cid:
        return

    # Exactly the 3 user-specified lattice offsets; NO distance-based search.
    # logical y = -row -> (x,y-2), (x+1,y+1), (x+1,y-1).
    emit_aa_lattice_edge(cid, col, row + 2,
        center_count, center_indices, positions, is_valid, table,
        width, height, col_offset, row_offset,
        out_pairs, out_start, out_end, out_values, out_count, max_edges)
    if draw_mode == 3:
        emit_aa_lattice_edge(cid, col + 1, row - 1,
            center_count, center_indices, positions, is_valid, table,
            width, height, col_offset, row_offset,
            out_pairs, out_start, out_end, out_values, out_count, max_edges)
        emit_aa_lattice_edge(cid, col + 1, row + 1,
            center_count, center_indices, positions, is_valid, table,
            width, height, col_offset, row_offset,
            out_pairs, out_start, out_end, out_values, out_count, max_edges)


@wp.kernel
def initialize_aa_valid_flags(
    is_valid: wp.array(dtype=wp.int32),
    is_candidate: wp.array(dtype=wp.int32),
):
    i = wp.tid()

    is_valid[i] = 1
    is_candidate[i] = 0


@wp.kernel
def calculate_center_six_neighbor_l(
    positions: wp.array(dtype=wp.vec3),
    center_indices: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
    is_valid: wp.array(dtype=wp.int32),
    anchor_id: wp.array(dtype=wp.int32),
    col_ids: wp.array(dtype=wp.int32),
    row_ids: wp.array(dtype=wp.int32),
    table: wp.array(dtype=wp.int32),
    width: int,
    height: int,
    col_offset: int,
    row_offset: int,
    min_l: wp.array(dtype=wp.float32),
    avg_l: wp.array(dtype=wp.float32),
    complete_neighbors: wp.array(dtype=wp.int32),
):
    """Exactly 6 logical AA neighbors of the central (nearest-origin) point.

    This reads already-built lattice indices; no distance-based neighbor search.
    All six must be present, unambiguous, and Valid. If any is missing or
    Invalid, leave Min/Avg unavailable (sentinel + 0 neighbors).
    """
    if wp.tid() != 0:
        return

    min_l[0] = 1.0e20
    avg_l[0] = 0.0
    complete_neighbors[0] = 0

    count = center_count[0]
    center = anchor_id[0]

    if center < 0 or center >= count:
        return

    # 기존 Min L / Avg L 유효성 검사
    if is_valid[center] != 1:
        return

    col = col_ids[center]
    row = row_ids[center]
    gx = col + col_offset
    gy = row + row_offset
    if gx < 0 or gx >= width or gy < 0 or gy >= height:
        return
    if table[gy * width + gx] != center:
        return

    p = positions[center_indices[center]]
    smallest = float(1.0e20)
    total = float(0.0)

    # row increases downward. These offsets include all six directions.
    for k in range(6):
        tc = col
        tr = row
        if k == 0:
            tr = row - 2
        elif k == 1:
            tr = row + 2
        elif k == 2:
            tc = col - 1
            tr = row - 1
        elif k == 3:
            tc = col - 1
            tr = row + 1
        elif k == 4:
            tc = col + 1
            tr = row - 1
        else:
            tc = col + 1
            tr = row + 1

        tx = tc + col_offset
        ty = tr + row_offset
        if tx < 0 or tx >= width or ty < 0 or ty >= height:
            return
        neighbor = table[ty * width + tx]
        # -1: missing, -2: duplicate/ambiguous; do NOT skip to a farther point.
        if neighbor < 0 or neighbor >= count or neighbor == center:
            return
        if is_valid[neighbor] != 1:
            return

        q = positions[center_indices[neighbor]]
        dx = q[0] - p[0]
        dy = q[1] - p[1]
        length = wp.sqrt(dx * dx + dy * dy)
        if length < smallest:
            smallest = length
        total += length

    min_l[0] = smallest
    avg_l[0] = total / 6.0
    complete_neighbors[0] = 6


@wp.kernel
def calculate_local_registry(
    raw_displacements: wp.array(dtype=wp.vec2),
    local_registry: wp.array(dtype=wp.vec2),
    d_cc: float,
):
    atom_id = wp.tid()

    u = raw_displacements[atom_id]

    # Graphene primitive lattice vectors
    #
    # a1 = (sqrt(3)*d_cc, 0)
    # a2 = (sqrt(3)*d_cc/2, 3*d_cc/2)

    a = wp.sqrt(3.0) * d_cc

    # Cartesian displacement u를
    # u = c1*a1 + c2*a2 형태로 변환
    c2 = u[1] / (1.5 * d_cc)
    c1 = u[0] / a - 0.5 * c2

    # Lattice translation의 정수 반복분 제거
    c1 = c1 - wp.floor(c1)
    c2 = c2 - wp.floor(c2)

    # 다시 Cartesian XY displacement로 변환
    x = a * c1 + 0.5 * a * c2
    y = 1.5 * d_cc * c2

    local_registry[atom_id] = wp.vec2(x, y)


def initialize_graphene():
    thread_count = STATE.row_count * STATE.max_atoms_per_row

    STATE.bond_counter.zero_()

    # 1. Reference graphene
    wp.launch(
        kernel=build_atom_positions,
        dim=thread_count,
        inputs=[
            STATE.n,
            STATE.row_count,
            STATE.max_atoms_per_row,
            STATE.atom_count,
            D_CC,
            STATE.base_positions,
        ],
        device=DEVICE,
    )

    # 2. Shared bond topology
    wp.launch(
        kernel=build_bonds,
        dim=thread_count,
        inputs=[
            STATE.n,
            STATE.row_count,
            STATE.max_atoms_per_row,
            STATE.atom_count,
            STATE.bonds,
            STATE.bond_counter,
        ],
        device=DEVICE,
    )

    # 3. Initial AA-stacked bilayer
    wp.launch(
        kernel=initialize_layers,
        dim=STATE.atom_count,
        inputs=[
            STATE.base_positions,
            STATE.bottom_positions,
            STATE.top_positions,
            INTERLAYER_DISTANCE,
        ],
        device=DEVICE,
    )

    wp.launch(
        kernel=calculate_bond_transforms,
        dim=STATE.bond_count,
        inputs=[
            STATE.bottom_positions,
            STATE.bonds,
            STATE.bottom_bond_positions,
            STATE.bottom_bond_orientations,
            STATE.bottom_bond_scales,
        ],
        device=DEVICE,
    )


def apply_top_rotation(theta_deg: float):
    theta_rad = math.radians(theta_deg)

    wp.launch(
        kernel=transform_top,
        dim=STATE.atom_count,
        inputs=[
            STATE.base_positions,
            STATE.top_positions,
            math.cos(theta_rad),
            math.sin(theta_rad),
            INTERLAYER_DISTANCE,
        ],
        device=DEVICE,
    )

    wp.launch(
        kernel=calculate_bond_transforms,
        dim=STATE.bond_count,
        inputs=[
            STATE.top_positions,
            STATE.bonds,
            STATE.top_bond_positions,
            STATE.top_bond_orientations,
            STATE.top_bond_scales,
        ],
        device=DEVICE,
    )


def calculate_moire_period(theta_deg: float):
    if abs(theta_deg) < 1.0e-8:
        return float("inf")

    theta_rad = math.radians(theta_deg)
    lattice_constant = math.sqrt(3.0) * D_CC

    return lattice_constant / (
        2.0 * math.sin(0.5 * theta_rad)
    )


def calculate_raw_displacement_field():
    wp.launch(
        kernel=calculate_raw_displacement,
        dim=STATE.atom_count,
        inputs=[
            STATE.bottom_positions,
            STATE.top_positions,
            STATE.raw_displacements,
        ],
        device=DEVICE,
    )


def calculate_local_registry_field():
    wp.launch(
        kernel=calculate_local_registry,
        dim=STATE.atom_count,
        inputs=[
            STATE.raw_displacements,
            STATE.local_registry,
            D_CC,
        ],
        device=DEVICE,
    )


def calculate_stacking_field():
    wp.launch(
        kernel=calculate_stacking,
        dim=STATE.atom_count,
        inputs=[
            STATE.local_registry,
            STATE.d_aa,
            STATE.d_ab,
            STATE.d_ba,
            STATE.stacking_types,
            D_CC,
        ],
        device=DEVICE,
    )


def calculate_aa_clusters():

    if STATE is None:
        return

    # theta = 0이면 전체가 하나의 AA 상태이므로
    # discrete moire AA center는 정의하지 않는다.
    if abs(RUNTIME.theta_deg) < 1.0e-8:
        STATE.aa_center_count.zero_()
        STATE.center_aa_cluster_size.zero_()
        return

    # --------------------------------------------------------
    # 1. AA atom -> Union-Find 초기화
    # --------------------------------------------------------

    wp.launch(
        kernel=initialize_aa_union_find,
        dim=STATE.atom_count,
        inputs=[
            STATE.stacking_types,
            STATE.aa_parent,
        ],
        device=DEVICE,
    )

    # --------------------------------------------------------
    # 2. AA-AA bond를 이용해 connected components 생성
    # --------------------------------------------------------

    wp.launch(
        kernel=union_aa_components,
        dim=STATE.bond_count,
        inputs=[
            STATE.bonds,
            STATE.aa_parent,
        ],
        device=DEVICE,
    )

    # --------------------------------------------------------
    # 3. 모든 AA atom이 직접 cluster root를 가리키도록 압축
    # --------------------------------------------------------

    wp.launch(
        kernel=compress_aa_parents,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_parent,
        ],
        device=DEVICE,
    )

    # --------------------------------------------------------
    # 4. cluster reduction buffer 초기화
    # --------------------------------------------------------

    wp.launch(
        kernel=initialize_aa_cluster_reduction,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_cluster_min_d,
            STATE.aa_cluster_center_atom,
        ],
        device=DEVICE,
    )

    # --------------------------------------------------------
    # 5. 각 cluster의 최소 d_aa 계산
    # --------------------------------------------------------

    wp.launch(
        kernel=reduce_aa_cluster_min_d,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_parent,
            STATE.d_aa,
            STATE.aa_cluster_min_d,
        ],
        device=DEVICE,
    )

    # --------------------------------------------------------
    # 6. 각 cluster의 실제 대표 atom 선택
    # --------------------------------------------------------

    wp.launch(
        kernel=select_aa_cluster_center,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_parent,
            STATE.d_aa,
            STATE.aa_cluster_min_d,
            STATE.aa_cluster_center_atom,
        ],
        device=DEVICE,
    )

    # --------------------------------------------------------
    # 7. 대표 atom index compact
    # --------------------------------------------------------

    STATE.aa_center_count.zero_()

    wp.launch(
        kernel=compact_aa_cluster_centers,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_parent,
            STATE.aa_cluster_center_atom,
            STATE.aa_center_indices,
            STATE.aa_center_count,
        ],
        device=DEVICE,
    )


@wp.kernel
def classify_aa_centers_by_hex_boundary(
    positions: wp.array(dtype=wp.vec3),
    center_indices: wp.array(dtype=wp.int32),
    center_count: wp.array(dtype=wp.int32),
    is_valid: wp.array(dtype=wp.int32),
    is_candidate: wp.array(dtype=wp.int32),
    half_x: float,
    half_y: float,
    margin: float,
):
    center_id = wp.tid()
    if center_id >= center_count[0]:
        return

    p = positions[center_indices[center_id]]
    x = wp.abs(p[0])
    y = wp.abs(p[1])

    # Hexagon: (+/-half_x, 0), (+/-half_x/2, +/-half_y).
    # 경계는 위/아래 수평변과 좌/우 기울어진 변으로 구성된다.
    # 부호 대칭을 사용하므로 사분면별 별도 분기가 불필요하다.
    slope = half_x / (2.0 * half_y)
    dist_to_horizontal = half_y - y
    dist_to_slant = (half_x - x - slope * y) / wp.sqrt(1.0 + slope * slope)
    boundary_distance = wp.min(dist_to_horizontal, dist_to_slant)

    # 점의 중심 좌표에서 6개 선분까지의 최소 Cartesian 수직 거리.
    # 내부 점이라도 margin 이내면 Invalid; 외부 점도 Invalid.
    if boundary_distance <= margin:
        is_valid[center_id] = 0
        is_candidate[center_id] = 1
    else:
        is_valid[center_id] = 1
        is_candidate[center_id] = 0


def calculate_aa_valid_candidates():
    if STATE is None:
        return

    # 각도 변경 시 이전 Valid / Invalid 결과를 초기화한다.
    wp.launch(
        kernel=initialize_aa_valid_flags,
        dim=STATE.atom_count,
        inputs=[STATE.aa_is_valid, STATE.aa_is_candidate],
        device=DEVICE,
    )

    # 모든 AA-center를 개별 판정한다. Row, 4사분면, 3축 인덱싱 불필요.
    wp.launch(
        kernel=classify_aa_centers_by_hex_boundary,
        dim=STATE.atom_count,
        inputs=[
            STATE.bottom_positions,
            STATE.aa_center_indices,
            STATE.aa_center_count,
            STATE.aa_is_valid,
            STATE.aa_is_candidate,
            0.5 * (STATE.analysis_x_max - STATE.analysis_x_min),
            0.5 * (STATE.analysis_y_max - STATE.analysis_y_min),
            AA_BOUNDARY_MARGIN,
        ],
        device=DEVICE,
    )


def calculate_aa_center_rows():
    """GPU column-first lattice indices: nearest center anchor -> (col,row)."""
    if STATE is None:
        return
    lm = RUNTIME.moire_period
    if not math.isfinite(lm) or lm <= 0.0:
        return
    wp.launch(
        kernel=find_aa_lattice_anchor,
        dim=1,
        inputs=[
            STATE.bottom_positions,
            STATE.aa_center_indices,
            STATE.aa_center_count,
            STATE.aa_lattice_anchor,
            STATE.aa_lattice_anchor_id,
        ],
        device=DEVICE,
    )
    half_theta = math.radians(RUNTIME.theta_deg) * 0.5
    wp.launch(
        kernel=assign_aa_center_row_ids,
        dim=STATE.atom_count,
        inputs=[
            STATE.bottom_positions,
            STATE.aa_center_indices,
            STATE.aa_center_count,
            STATE.aa_lattice_anchor,
            math.cos(half_theta),
            math.sin(half_theta),
            lm,
            STATE.aa_lattice_col_ids,
            STATE.aa_center_row_ids,
        ],
        device=DEVICE,
    )


def calculate_center_aa_cluster_size():
    """중심 AA Cluster에 속하는 원자 수만 계산한다."""
    if STATE is None:
        return

    # 이전 theta의 집계값 초기화
    STATE.center_aa_cluster_size.zero_()

    # theta=0에서는 discrete AA Cluster를 정의하지 않음
    if abs(RUNTIME.theta_deg) < 1.0e-8:
        return

    wp.launch(
        kernel=count_center_aa_cluster,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_parent,
            STATE.aa_center_indices,
            STATE.aa_lattice_anchor_id,
            STATE.aa_center_count,
            STATE.center_aa_cluster_size,
        ],
        device=DEVICE,
    )


def calculate_local_l_candidates():
    """GPU dense lookup table -> exactly 3 logical-neighbor edges per center."""
    if STATE is None:
        return
    STATE.l_count.zero_()
    # calculate_center_six_neighbor_l resets Min/Avg each evaluation.
    STATE.aa_lattice_collision_count.zero_()
    STATE.aa_lattice_oob_count.zero_()
    wp.launch(
        kernel=clear_aa_lattice_table,
        dim=STATE.aa_lattice_width * STATE.aa_lattice_height,
        inputs=[STATE.aa_lattice_table],
        device=DEVICE,
    )
    wp.launch(
        kernel=build_aa_lattice_table,
        dim=STATE.atom_count,
        inputs=[
            STATE.aa_center_count,
            STATE.aa_lattice_col_ids,
            STATE.aa_center_row_ids,
            STATE.aa_lattice_table,
            STATE.aa_lattice_width,
            STATE.aa_lattice_height,
            STATE.aa_lattice_col_offset,
            STATE.aa_lattice_row_offset,
            STATE.aa_lattice_collision_count,
            STATE.aa_lattice_oob_count,
        ],
        device=DEVICE,
    )
    # Separate scientific result: six actual neighbors of the origin anchor.
    # Independent of L Connections visibility and of vertical-only debug mode.
    wp.launch(
        kernel=calculate_center_six_neighbor_l,
        dim=1,
        inputs=[
            STATE.bottom_positions,
            STATE.aa_center_indices,
            STATE.aa_center_count,
            STATE.aa_is_valid,
            STATE.aa_lattice_anchor_id,
            STATE.aa_lattice_col_ids,
            STATE.aa_center_row_ids,
            STATE.aa_lattice_table,
            STATE.aa_lattice_width,
            STATE.aa_lattice_height,
            STATE.aa_lattice_col_offset,
            STATE.aa_lattice_row_offset,
            STATE.min_l,
            STATE.avg_l,
            STATE.center_l_neighbor_count,
        ],
        device=DEVICE,
    )
    wp.launch(
        kernel=build_aa_lattice_edges,
        dim=STATE.atom_count,
        inputs=[
            STATE.bottom_positions,
            STATE.aa_center_indices,
            STATE.aa_center_count,
            STATE.aa_is_valid,
            STATE.aa_lattice_col_ids,
            STATE.aa_center_row_ids,
            STATE.aa_lattice_table,
            STATE.aa_lattice_width,
            STATE.aa_lattice_height,
            STATE.aa_lattice_col_offset,
            STATE.aa_lattice_row_offset,
            STATE.l_atom_pairs,
            STATE.l_start_positions,
            STATE.l_end_positions,
            STATE.l_values,
            STATE.l_count,
            STATE.max_l_candidates,
            L_LATTICE_DRAW_MODE,
        ],
        device=DEVICE,
    )
    # Debug readbacks are optional and NEVER part of GPU/CPU calculation.
    if DEBUG_LATTICE_INDEX:
        count = int(STATE.aa_center_count.numpy()[0])
        cols = STATE.aa_lattice_col_ids.numpy()[:count]
        rows = STATE.aa_center_row_ids.numpy()[:count]
        valid = STATE.aa_is_valid.numpy()[:count]
        atom_ids = STATE.aa_center_indices.numpy()[:count]
        positions = STATE.bottom_positions.numpy()
        order = sorted(range(count), key=lambda i: (abs(int(cols[i])) + abs(int(rows[i])), int(cols[i]), int(rows[i])))
        print(f"[LATTICE] theta={RUNTIME.theta_deg:.3f} count={count} "
              f"anchor={STATE.aa_lattice_anchor.numpy()[0]} "
              f"collisions={int(STATE.aa_lattice_collision_count.numpy()[0])} "
              f"out_of_bounds={int(STATE.aa_lattice_oob_count.numpy()[0])} "
              f"edges={min(int(STATE.l_count.numpy()[0]), STATE.max_l_candidates)}")
        for cid in order[:DEBUG_LATTICE_LIMIT]:
            p = positions[int(atom_ids[cid])]
            print(f"  center_id={cid:5d} grid=(x={int(cols[cid]):+d}, "
                  f"y={-int(rows[cid]):+d}) valid={int(valid[cid])} "
                  f"physical=({float(p[0]):+.3f},{float(p[1]):+.3f})")


def calculate_stacking_color_field():
    """Refresh top atom colors without modifying AA/AB/BA classification.

    AA/AB/BA is always calculated for Moire analysis; this option affects
    only the color sent to the top-layer USD/Fabric PointInstancer.
    """
    if STATE is None:
        return
    if RUNTIME.stacking_atom_colors_enabled:
        wp.launch(
            kernel=calculate_stacking_colors,
            dim=STATE.atom_count,
            inputs=[STATE.stacking_types, STATE.top_atom_colors],
            device=DEVICE,
        )
    else:
        wp.launch(
            kernel=fill_top_uniform_atom_colors,
            dim=STATE.atom_count,
            inputs=[STATE.top_atom_colors],
            device=DEVICE,
        )


def calculate(theta_deg: float):

    # --------------------------------------------------------
    # 1. Geometry update
    # --------------------------------------------------------
    RUNTIME.theta_deg = theta_deg
    apply_top_rotation(theta_deg)

    # --------------------------------------------------------
    # 2. Global rigid-TBG quantity
    # --------------------------------------------------------

    RUNTIME.moire_period = calculate_moire_period(theta_deg)

    # --------------------------------------------------------
    # 3. Local spatial relationship
    #
    # Current rigid implementation:
    #     analytic local registry / displacement
    #
    # Future non-rigid implementation:
    #     rebuild spatial index
    #     find interlayer neighbors
    # --------------------------------------------------------

    calculate_raw_displacement_field()
    calculate_local_registry_field()

    # --------------------------------------------------------
    # 4. Local stacking
    #
    # AA / AB / BA
    # --------------------------------------------------------

    calculate_stacking_field()

    calculate_aa_clusters()
    
    # Center 좌표만 사용하여 육각형 경계 + 안전마진 판정.
    calculate_aa_valid_candidates()

    # All AA centers get stable integer (col,row) BEFORE validity filtering.
    # Unlike old Y-bins, these indices are aligned to the rotated Moire axes.
    # No Row compaction/sort / CPU synchronization is needed for L connections.
    calculate_aa_center_rows()
    calculate_center_aa_cluster_size()
    calculate_local_l_candidates()

    calculate_stacking_color_field()
