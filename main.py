import sys, os
sys.setrecursionlimit(10000)

def solve_one(U, masks):
    full0 = (1 << U) - 1
    masks = list({m & full0 for m in masks if m & full0})
    union = 0
    for m in masks:
        union |= m
    if union != full0:
        return -1
    if U == 0:
        return 0
    forced = 0
    alive = full0
    # Fixed-point reduction, batched: dominated masks, essential masks
    # (sole coverer of some element), dominated elements.
    while alive:
        masks = list({m & alive for m in masks if m & alive})
        if not masks:
            return -1
        masks.sort(key=int.bit_count, reverse=True)
        kept = []
        for m in masks:
            for k in kept:
                if m | k == k:
                    break
            else:
                kept.append(m)
        masks = kept
        if alive in masks:
            return forced + 1
        cnt = [0] * U
        sole = [0] * U
        for m in masks:
            mm = m
            while mm:
                lsb = mm & -mm
                e = lsb.bit_length() - 1
                cnt[e] += 1
                sole[e] = m
                mm ^= lsb
        ess = set()
        mm = alive
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            if cnt[e] == 0:
                return -1
            if cnt[e] == 1:
                ess.add(sole[e])
            mm ^= lsb
        if ess:
            forced += len(ess)
            for m in ess:
                alive &= ~m
            masks = [m for m in masks if m not in ess]
            continue
        # dominated elements: coverers(f) strictly inside coverers(e) => e redundant
        elems = []
        mm = alive
        while mm:
            lsb = mm & -mm
            elems.append(lsb.bit_length() - 1)
            mm ^= lsb
        coverers = {e: 0 for e in elems}
        for i, m in enumerate(masks):
            mm = m
            while mm:
                lsb = mm & -mm
                coverers[lsb.bit_length() - 1] |= 1 << i
                mm ^= lsb
        redundant = 0
        for e in elems:
            ce = coverers[e]
            for f in elems:
                if f != e:
                    cf = coverers[f]
                    if cf != ce and cf | ce == ce:
                        redundant |= 1 << e
                        break
        if redundant:
            alive &= ~redundant
            continue
        break
    if not alive:
        return forced
    # relabel
    remap = {}
    mm = alive
    while mm:
        lsb = mm & -mm
        remap[lsb.bit_length() - 1] = len(remap)
        mm ^= lsb
    U2 = len(remap)
    nmasks = []
    for m in masks:
        nm = 0
        mm = m & alive
        while mm:
            lsb = mm & -mm
            nm |= 1 << remap[lsb.bit_length() - 1]
            mm ^= lsb
        if nm:
            nmasks.append(nm)
    masks = list({m for m in nmasks})
    masks.sort(key=int.bit_count, reverse=True)
    kept = []
    for m in masks:
        for k in kept:
            if m | k == k:
                break
        else:
            kept.append(m)
    masks = kept
    full = (1 << U2) - 1
    if full in masks:
        return forced + 1
    sizes = [m.bit_count() for m in masks]
    max_size = sizes[0]
    cap = [0]
    for s in sizes:
        cap.append(cap[-1] + s)
    by_elem = [[] for _ in range(U2)]
    for m in masks:
        mm = m
        while mm:
            lsb = mm & -mm
            by_elem[lsb.bit_length() - 1].append(m)
            mm ^= lsb
    conflict = [0] * U2
    for e in range(U2):
        c = 0
        for m in by_elem[e]:
            c |= m
        conflict[e] = c
    order = sorted(range(U2), key=lambda e: conflict[e].bit_count())
    elem_order = sorted(range(U2), key=lambda e: len(by_elem[e]))
    for e in range(U2):
        by_elem[e].sort(key=int.bit_count, reverse=True)

    def packing_lb(uncovered):
        cnt = 0
        avail = uncovered
        for e in order:
            if avail >> e & 1:
                cnt += 1
                avail &= ~conflict[e]
                if not avail:
                    break
        return cnt

    def greedy(power):
        uncovered = full
        used = 0
        pool = list(masks)
        while uncovered:
            best = -1
            best_m = 0
            for m in pool:
                g = (m & uncovered).bit_count()
                score = g if power == 1 else g * g
                if score > best:
                    best = score
                    best_m = m
            uncovered &= ~best_m
            pool.remove(best_m)
            used += 1
        return used

    def greedy_rarity():
        w = [1.0 / len(by_elem[e]) for e in range(U2)]
        uncovered = full
        used = 0
        pool = list(masks)
        while uncovered:
            best = -1.0
            best_m = 0
            for m in pool:
                mm = m & uncovered
                score = 0.0
                while mm:
                    lsb = mm & -mm
                    score += w[lsb.bit_length() - 1]
                    mm ^= lsb
                if score > best:
                    best = score
                    best_m = m
            uncovered &= ~best_m
            pool.remove(best_m)
            used += 1
        return used
    ub = min(greedy(1), greedy(2), greedy_rarity())
    lb = 1
    while cap[lb] < U2:
        lb += 1
    p = packing_lb(full)
    if p > lb:
        lb = p
    if ub == lb:
        return forced + ub
    failed = {}

    def dfs(uncovered, slots):
        if not uncovered:
            return True
        if slots == 1:
            e = (uncovered & -uncovered).bit_length() - 1
            for m in by_elem[e]:
                if uncovered & ~m == 0:
                    return True
            return False
        if uncovered.bit_count() > cap[slots]:
            return False
        prev = failed.get(uncovered)
        if prev is not None and prev >= slots:
            return False
        if slots <= 6 and packing_lb(uncovered) > slots:
            failed[uncovered] = slots
            return False
        chosen = -1
        for e in elem_order:
            if uncovered >> e & 1:
                chosen = e
                break
        cands = by_elem[chosen]
        if len(cands) > 1:
            cands = sorted(cands, key=lambda m: (m & uncovered).bit_count(), reverse=True)
        tried = []
        for m in cands:
            gain = m & uncovered
            for g in tried:
                if gain | g == g:
                    break
            else:
                tried.append(gain)
                if dfs(uncovered & ~m, slots - 1):
                    return True
        if prev is None or slots > prev:
            failed[uncovered] = slots
        return False

    best = ub
    for k in range(ub - 1, lb - 1, -1):
        failed.clear()
        if dfs(full, k):
            best = k
        else:
            break
    return forced + best

def main():
    raw = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open(os.path.join("/input", name), "rb") as f:
                raw = f.read()
            out_path = os.path.join("/output", name[:-3] + ".out")
            break
    if raw is None:
        raw = sys.stdin.buffer.read()
    data = list(map(int, raw.split()))
    if not data:
        return
    idx = 0
    t = data[idx]; idx += 1
    out = []
    for _ in range(t):
        if idx >= len(data):
            break
        U = data[idx]; M = data[idx + 1]; idx += 2
        masks = []
        for _ in range(M):
            k = data[idx]; idx += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << data[idx]; idx += 1
            masks.append(mask)
        out.append(str(solve_one(U, masks)))
    text = "\n".join(out) + "\n"
    if out_path:
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)

if __name__ == "__main__":
    main()
