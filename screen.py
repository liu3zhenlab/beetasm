"""Classify contigs as organelle, contaminant, short, review or keep."""
import collections

PLANT = '33090'
FOREIGN = {'2', '2157', '10239', '4751', '33208'}   # bacteria, archaea, viruses, fungi, animals


def merged(intervals):
    """total length of overlapping intervals"""
    tot = end = 0
    for s, e in sorted(intervals):
        if e > end:
            tot += e - max(s, end)
            end = e
    return tot


def coverage(paf, min_identity=0):
    """fraction of each query covered by its merged alignments"""
    iv, ln = collections.defaultdict(list), {}
    for l in open(paf):
        x = l.split('\t')
        if int(x[9]) / max(1, int(x[10])) >= min_identity:
            iv[x[0]].append((int(x[2]), int(x[3])))
            ln[x[0]] = int(x[1])
    return {c: merged(v) / ln[c] for c, v in iv.items()}


def taxonomy(path):
    parent, name = {}, {}
    for l in open(path):
        x = [i.strip() for i in l.split('|')]
        parent[x[0]], name[x[0]] = x[1], x[4]
    if PLANT not in parent or '2' not in parent:
        raise SystemExit('taxonomy could not be read: ' + path)
    memo = {}

    def group(t):
        if t not in memo:
            x, g = t, 'other'
            for _ in range(100):
                if x == PLANT:
                    g = 'plant'
                    break
                if x in FOREIGN:
                    g = 'foreign'
                    break
                if x not in parent or parent[x] == x:
                    break
                x = parent[x]
            memo[t] = g
        return memo[t]
    return group, name


def call(org, ref, foreign, plant, organelle_cov, foreign_frac, max_ref_cov):
    is_foreign = foreign >= foreign_frac and foreign > 5 * plant
    if org >= organelle_cov:
        return 'organelle'
    if is_foreign and ref < max_ref_cov:
        return 'contaminant'
    # partial organelle match, foreign signal in a beet-like contig, or no sign of being beet
    if org >= .5 or is_foreign or (ref < max_ref_cov and plant < .01):
        return 'review'
    return 'keep'


def classify(fa, orgpaf, refpaf, kout, taxfile, out, organelle_cov, foreign_frac, max_ref_cov, drop_review,
             min_contig=0):
    from beetasm import fasta, write_fasta
    group, name = taxonomy(taxfile)
    org, ref, kr = coverage(orgpaf, .9), coverage(refpaf), {}
    for l in open(kout):
        x = l.rstrip('\n').split('\t')
        n, tot = collections.Counter(), 0
        for tok in x[4].split():
            t, k = tok.split(':')
            if t in ('A', '|'):
                continue
            tot += int(k)
            if t != '0':
                n[group(t)] += int(k)
        kr[x[1]] = (x[2], n['foreign'] / max(tot, 1), n['plant'] / max(tot, 1))
    drop = {'organelle', 'contaminant', 'short'} | ({'review'} if drop_review else set())
    calls = {k: [0, 0] for k in ('keep', 'organelle', 'contaminant', 'short', 'review')}
    removed, big, lengths, taxa = 0, [], [], collections.Counter()
    with open(out + '.screen.tsv', 'w') as o, open(out + '.clean.fasta', 'w') as f, \
            open(out + '.removed.fasta', 'w') as rm:
        o.write('contig\tlength\tgc\torganelle_cov\tref_cov\tkraken_taxon\tforeign_kmer_frac\t'
                'plant_kmer_frac\tcall\n')
        for c, s in fasta(fa):
            if c not in kr:
                raise SystemExit('contig missing from the Kraken2 output: ' + c)
            t, fk, pk = kr[c]
            oc, rc, L, u = org.get(c, 0), ref.get(c, 0), len(s), s.upper()
            k = call(oc, rc, fk, pk, organelle_cov, foreign_frac, max_ref_cov)
            if k in ('keep', 'review') and L <= min_contig:
                k = 'short'
            calls[k][0] += 1
            calls[k][1] += L
            o.write('%s\t%d\t%.3f\t%.3f\t%.3f\t%s\t%.3f\t%.3f\t%s\n' % (
                c, L, (u.count('G') + u.count('C')) / L, oc, rc, name.get(t, 'unclassified'), fk, pk, k))
            if k == 'contaminant':
                taxa[name.get(t, t)] += L
            if k in drop:
                write_fasta(rm, c, s)
                if k != 'short':             # the safety limit is about wrong calls, not about length
                    removed += L
                if L > 1e6 and k != 'short':
                    big.append(c)
            else:
                write_fasta(f, c, s)
                lengths.append(L)
    if not lengths:
        raise SystemExit('the screen removed every contig of ' + fa)
    from beetasm import stats
    return dict(calls=calls, removed_bp=removed, big_removed=big, contaminant_taxa=taxa.most_common(5),
                clean=stats(lengths))
