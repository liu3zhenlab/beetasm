"""Collect results of a run into report.md and summary.tsv."""
import glob, json, os, re


def busco_table(d):
    """{gene: status} from a BUSCO full_table.tsv"""
    s = {}
    for l in open(glob.glob(glob.escape(d) + '/run_*/full_table.tsv')[0]):
        if l[0] != '#':
            x = l.rstrip('\n').split('\t')
            s[x[0]] = x[1]
    return s


def busco_summary(d):
    t = open(glob.glob(glob.escape(d) + '/short_summary*.txt')[0]).read()
    C, S, D, F, M, n = re.search(
        r'C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)', t).groups()
    stop = re.search(r'(\d+)\s+Complete BUSCOs.*?of which (\d+) contain internal stop', t)
    return dict(C=float(C), S=float(S), D=float(D), F=float(F), M=float(M), n=int(n),
                stop=round(100 * int(stop[2]) / max(1, int(stop[1])), 1) if stop else None)


def make(run, lineage, ref, ref_busco, extra=()):
    A, two = run.asms, len(run.asms) == 2     # hap1 and hap2, or only primary for an inbred
    pre, L, W = run.pre, [], []
    J = lambda *p: json.load(open(run.p(*p)))
    rd, asm = J('01_reads', 'reads.json'), J('02_hifiasm', 'assembly.json')
    scr = {h: J('03_screen', '%s.%s.screen.json' % (pre, h)) for h in A}
    sca = {h: J('04_scaffold', '%s.%s.scaffold.json' % (pre, h)) for h in A}
    W += rd.get('warnings', []) + asm['warnings']
    tsv = []

    def table(head, rows):
        L.append('| ' + ' | '.join(head) + ' |')
        L.append('|' + '---|' * len(head))
        L.extend('| ' + ' | '.join(map(str, r)) + ' |' for r in rows)
        L.append('')

    L += ['## Reads and coverage', '']
    table(['File', 'Reads', 'Bases (Gb)'],
          [(os.path.basename(f.get('file') or f['bam']), '{:,}'.format(f['reads']), '%.2f' % (f['bases'] / 1e9)) for f in rd['files']])
    L += ['Homozygous coverage used by hifiasm: **%s** (expected from the read total: %s).' %
          (asm['hom_cov'] or 'not reported', asm['expected']), '', '## Contigs', '']
    sets = [('Primary' if k == 'primary' else k, v) for k, v in asm['stats'].items()]
    sets += [('%s screened' % ('Primary' if h == 'primary' else h), scr[h]['clean']) for h in A]
    table(['Assembly', 'Contigs', 'Total (Mb)', 'N50 (Mb)', 'L50', 'Longest (Mb)'],
          [(n, s['contigs'], '%.1f' % (s['total'] / 1e6), '%.2f' % (s['N50'] / 1e6), s['L50'],
            '%.1f' % (s['longest'] / 1e6)) for n, s in sets])
    for n, s in sets:
        tsv += [(n.replace(' ', '_'), k, v) for k, v in s.items()]
    a, b = scr[A[0]]['clean']['total'], scr[A[-1]]['clean']['total']
    if abs(a - b) / max(a, b) > .1:
        W.append('screened haplotypes differ in length by %.0f%%; look at BUSCO duplication and consider '
                 'a different --similarity' % (100 * abs(a - b) / max(a, b)))
    L += ['## Screen', '']
    table(['Call'] + [h + x for h in A for x in (' contigs', ' Mb')],
          [[k if k != 'short' else 'short (up to {:,} bp)'.format(run.c['min_contig'])] +
           [i for h in scr for i in (scr[h]['calls'][k][0], '%.2f' % (scr[h]['calls'][k][1] / 1e6))]
           for k in ('keep', 'organelle', 'contaminant', 'short', 'review')
           if k != 'short' or run.c.get('min_contig')])
    for h in scr:
        for t, x in scr[h]['contaminant_taxa']:
            L.append('- %s contaminant: %s, %.2f Mb' % (h, t, x / 1e6))
        if scr[h]['calls']['review'][0]:
            W.append('%s has %d contig(s) marked "review" in 03_screen/%s.%s.screen.tsv' %
                     (h, scr[h]['calls']['review'][0], pre, h))
        tsv += [(h, 'screen_%s_bp' % k, v[1]) for k, v in scr[h]['calls'].items()]
    L += ['', '## Scaffolds (Mb)', '']
    rows = []
    for _, n, x in ref:
        if n.startswith('chr'):
            y = [sca[h]['lengths'].get(n, 0) for h in A]
            diff = 100 * (y[0] - y[-1]) / max(y + [1])
            rows.append([n, '%.1f' % (x / 1e6)] + ['%.1f' % (i / 1e6) for i in y] + ['%+.0f%%' % diff] * two)
            tsv += [(h, n, i) for h, i in zip(A, y)]
            if abs(diff) > 10:
                W.append('%s differs between haplotypes by %.0f%%: real variation, or contigs in the wrong '
                         'haplotype or left unplaced' % (n, abs(diff)))
    rows.append(['**All chr, without gaps**', '%.1f' % (sum(x for _, n, x in ref if n.startswith('chr')) / 1e6)] +
                ['%.1f (%.1f%%)' % (sca[h]['chr_bp'] / 1e6, 100 * sca[h]['chr_bp'] / scr[h]['clean']['total'])
                 for h in A] + [''] * two)
    table(['', 'EL10.2'] + list(A) + ['hap1 vs hap2'] * two, rows)
    if not run.c['skip_organelle']:
        org = J('05_organelle', 'organelle.json')
        W += org['warnings']
        L += ['## Organelle genomes', '']
        rows = []
        for k, name in (('pt', 'pt (chloroplast)'), ('mt', 'mt (mitochondrion)')):
            i = org['info'][k]
            if not i['complete']:
                rows.append([name, 'not complete: ' + i['problem'], '', i['cutoff'], '', '', ''])
                continue
            r = i['refs'][0] if i['refs'] else ('none', 0, 0, 0)
            rows.append([name, '{:,}, circular'.format(i['length']), '{:,}'.format(i['depth']), i['cutoff'], r[0],
                         '%.2f%%' % (100 * r[1]), '%.1f%%' % (100 * r[3])])
            tsv += [(k, 'length', i['length']), (k, 'depth', i['depth'])]
        table(['Genome', 'Length (bp)', 'Depth', 'Oatk cutoff', 'Closest known genome', 'Identity where aligned',
               'Share aligned to it'], rows)
    fin = J('06_final', 'final.json')
    L += ['## Final assembly (`%s/`)' % run.folder('06_final'), '']
    table(['Assembly', 'Sequences', 'Total (Mb)', 'Chromosomes (Mb, with gaps)', 'pt (kb)', 'mt (kb)', 'Unplaced contigs',
           'Unplaced (Mb)'],
          [(h, f['sequences'], '%.1f' % (f['total'] / 1e6), '%d (%.1f)' % (f['chromosomes'], f['size']['chr'] / 1e6)) +
           tuple('%.1f' % (f['size'][k] / 1e3) if f['size'][k] else 'none' for k in ('pt', 'mt')) +
           (f['unplaced'], '%.1f' % (f['size']['unplaced'] / 1e6)) for h, f in fin.items()])
    for h, f in fin.items():
        tsv += [(h, 'final_' + k, v) for k, v in [('total', f['total']), ('sequences', f['sequences'])]]
        tsv += [(h, 'final_%s_bp' % k, v) for k, v in f['size'].items()]
    if not run.c['skip_busco']:
        B = {k: run.p('07_busco', '%s.%s' % (pre, k)) for k in asm['stats']}
        S = {k: busco_summary(d) for k, d in B.items()}
        L += ['## BUSCO (%s, %%)' % lineage, '']
        table(['Assembly', 'Complete', 'Single', 'Duplicated', 'Fragmented', 'Missing', 'Internal stops*'],
              [(k, s['C'], s['S'], s['D'], s['F'], s['M'], 'n/a' if s['stop'] is None else s['stop'])
               for k, s in list(S.items()) + [('EL10.2 (reference)', ref_busco)]])
        L += ['*Share of complete genes. EL10.2 has %s%% itself, so a similar value does not point to '
              'assembly errors.' % ref_busco['stop'], '']
        if two:
            t1, t2 = busco_table(B['hap1']), busco_table(B['hap2'])
            swap = [g for g in t1 if {t1[g], t2.get(g)} == {'Missing', 'Duplicated'}]
            L += ['Genes missing from one haplotype but duplicated in the other (possible misassignment): '
                  '**%d** of %d.' % (len(swap), len(t1)), '']
            if len(swap) > .02 * len(t1):
                W.append('%d BUSCO genes look assigned to the wrong haplotype' % len(swap))
        for k, s in S.items():
            tsv += [(k, 'busco_' + x, v) for x, v in s.items()]
    L += extra
    L += ['## Limits', '']
    if two:
        L += ['- Phasing comes from HiFi reads alone: it is local, and a contig can switch between parents.',
              '- hap1 and hap2 are arbitrary labels; neighbouring contigs in a scaffold can come from different '
              'parents. Hi-C or parental reads are needed for chromosome-scale phasing.']
    else:
        L += ['- The assembly is not phased. Where the plant is still heterozygous, both alleles can be present '
              'as separate contigs, which shows as BUSCO duplication.']
        if not run.c['skip_busco'] and S['primary']['D'] > 10:
            W.append('BUSCO duplication is %.1f%% (EL10.2: %s%%): both haplotypes may be present, and '
                     '--genome-type heterozygous may be the right choice' % (S['primary']['D'], ref_busco['D']))
    if not run.c['skip_organelle']:
        L += ['- mt is one possible arrangement. Plant mitochondria usually hold several, joined differently at long '
              'repeats, which reads shorter than the repeats cannot settle. Do not draw conclusions on structure from it.']
        if two:
            L += ['- pt and mt are the same in both final files. Keep one copy if you join hap1 and hap2 into one file.']
    L += ['- Contig order and orientation follow EL10.2, so rearrangements between contigs are hidden.', '']
    top = ['# %s %s assembly' % (pre, 'phased' if two else 'inbred (not phased)'), '']
    if W:
        top += ['## Check these', ''] + ['- ' + w for w in W] + ['']
    d = run.d('08_report')
    open(d + '/report.md', 'w').write('\n'.join(top + L))
    with open(d + '/summary.tsv', 'w') as o:
        o.write('assembly\tmeasure\tvalue\n')
        o.writelines('%s\t%s\t%s\n' % r for r in tsv)
