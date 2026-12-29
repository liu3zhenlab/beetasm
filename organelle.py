"""Choose the organelle genomes from Oatk output, and merge them with the nuclear scaffolds."""
import collections, os, re

SIZE = dict(pt=(120e3, 180e3), mt=(200e3, 700e3))        # plausible complete beet organelle genomes


def rc(s):
    return s.translate(str.maketrans('ACGTacgt', 'TGCAtgca'))[::-1]


def oatk_contigs(path):
    """[(sequence, circular, depth)] of an Oatk *.ctg.fasta"""
    out = []
    if os.path.exists(path):
        for l in open(path):
            if l[0] == '>':
                w, c = re.search(r'wlength=([\d.]+)', l), 'circular=true' in l
                out.append([[], c, float(w[1]) if w else 0])
            else:
                out[-1][0].append(l.strip())
    out = [(''.join(s), c, w) for s, c, w in out]
    return [(s, c, w / len(s)) for s, c, w in out if s]


def problem(kind, ctg):
    """'' if the contigs are one complete circle, otherwise what is wrong"""
    if not ctg:
        return 'not found'
    if len(ctg) > 1 or not ctg[0][1]:
        return '%d piece(s), %s' % (len(ctg), ', '.join(
            '%d bp %s' % (len(s), 'circular' if c else 'linear') for s, c, _ in ctg))
    lo, hi = SIZE[kind]
    n = len(ctg[0][0])
    return '' if lo <= n <= hi else 'a circle of %d bp, outside the expected %d-%d kb' % (n, lo / 1e3, hi / 1e3)


def rotate(seq, ref, k=31, span=3000):
    """circular seq, turned to the strand and start of ref; None if the start of ref is not found in it"""
    ref, votes = ref.upper(), collections.Counter()
    for s, x in (('+', seq.upper()), ('-', rc(seq).upper())):
        y, n = x + x[:k - 1], len(x)
        for i in range(0, min(span, len(ref) - k), 10):
            p = y.find(ref[i:i + k])
            if p >= 0 and y.find(ref[i:i + k], p + 1) < 0:        # unique matches only
                votes[s, (p - i) % n, i] += 1
    if not votes:
        return None
    strand = collections.Counter(s for s, _, _ in votes).most_common(1)[0][0]
    start = min((i, p) for s, p, i in votes if s == strand)[1]    # the match nearest the start of ref
    x = seq if strand == '+' else rc(seq)
    return x[start:] + x[:start]


def paf_summary(path):
    """[(reference, identity, fraction of the reference and of the query aligned)], best first"""
    from screen import merged
    d = collections.defaultdict(list)
    for l in open(path):
        x = l.split('\t')
        d[x[5]].append([int(x[i]) for i in (7, 8, 2, 3, 9, 10, 6, 1)])
    r = [(k, sum(i[4] for i in v) / sum(i[5] for i in v), merged([i[:2] for i in v]) / v[0][6],
          merged([i[2:4] for i in v]) / v[0][7]) for k, v in d.items()]
    return sorted(r, key=lambda i: -i[3])


def merge(scaffolds, agp, organelles, out):
    """write out.fasta and out.agp: chromosomes, pt, mt, then unplaced contigs by length"""
    from beetasm import fasta, write_fasta
    seq = dict(fasta(scaffolds))
    clash = [k for k in organelles if k in seq]
    if clash:
        raise SystemExit('the scaffolds already contain ' + ' '.join(clash))
    is_chr = lambda n: re.fullmatch(r'chr\d+', n)
    chrs = sorted((n for n in seq if is_chr(n)), key=lambda n: int(n[3:]))
    rest = sorted((n for n in seq if not is_chr(n)), key=lambda n: -len(seq[n]))
    rows = collections.defaultdict(list)
    for l in open(agp):
        if l[0] != '#':
            rows[l.split('\t')[0]].append(l)
    size = dict(chr=0, pt=0, mt=0, unplaced=0)
    with open(out + '.fasta', 'w') as f, open(out + '.agp', 'w') as a:
        a.write('## agp-version 2.1\n')
        for n in chrs + list(organelles) + rest:
            s = organelles.get(n) or seq[n]
            write_fasta(f, n, s)
            if n in organelles:
                a.write('%s\t1\t%d\t1\tW\t%s\t1\t%d\t+\n' % (n, len(s), n, len(s)))
            else:
                a.writelines(rows[n])
            size[n if n in organelles else 'chr' if is_chr(n) else 'unplaced'] += len(s)
    return dict(size=size, sequences=len(seq) + len(organelles), chromosomes=len(chrs), unplaced=len(rest),
                total=sum(size.values()))
