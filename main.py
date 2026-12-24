import sys, os
sys.setrecursionlimit(10000)

def solve_one(U, masks):
    full = (1 << U) - 1
    masks = list({m for m in masks if m})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full in masks:
        return 1
    masks.sort(key=int.bit_count, reverse=True)
    kept = []
    for m in masks:
        for k in kept:
            if m | k == k:
                break
        else:
            kept.append(m)
    masks = kept
    max_size = masks[0].bit_count()
    sizes = [m.bit_count() for m in masks]
    by_elem = [[] for _ in range(U)]
    for m in masks:
        mm = m
        while mm:
            lsb = mm & -mm
            by_elem[lsb.bit_length() - 1].append(m)
            mm ^= lsb
    conflict = [0] * U
    for e in range(U):
        c = 0
        for m in by_elem[e]:
            c |= m
        conflict[e] = c

    order = sorted(range(U), key=lambda e: conflict[e].bit_count())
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

    uncovered = full
    greedy = 0
    while uncovered:
        best_gain = -1
        best_mask = 0
        for m in masks:
            gain = (m & uncovered).bit_count()
            if gain > best_gain:
                best_gain = gain
                best_mask = m
        uncovered &= ~best_mask
        greedy += 1
    lb = -(-U // max_size)
    s = 0
    for i, sz in enumerate(sizes):
        s += sz
        if s >= U:
            if i + 1 > lb:
                lb = i + 1
            break
    p = packing_lb(full)
    if p > lb:
        lb = p
    if greedy == lb:
        return greedy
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
        if uncovered.bit_count() > slots * max_size:
            return False
        prev = failed.get(uncovered)
        if prev is not None and prev >= slots:
            return False
        if slots <= 6 and packing_lb(uncovered) > slots:
            failed[uncovered] = slots
            return False
        chosen = -1
        chosen_count = 1 << 30
        mm = uncovered
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            c = len(by_elem[e])
            if c < chosen_count:
                chosen_count = c
                chosen = e
                if c <= 2:
                    break
            mm ^= lsb
        cands = by_elem[chosen]
        if len(cands) > 1:
            cands = sorted(cands, key=lambda m: (m & uncovered).bit_count(), reverse=True)
        tried = []
        for m in cands:
            gain_mask = m & uncovered
            for g in tried:
                if gain_mask | g == g:
                    break
            else:
                tried.append(gain_mask)
                if dfs(uncovered & ~m, slots - 1):
                    return True
        if prev is None or slots > prev:
            failed[uncovered] = slots
        return False

    for k in range(lb, greedy):
        failed.clear()
        if dfs(full, k):
            return k
    return greedy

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
