"""Commands and the procedure paragraph of the report, taken from the step logs."""
import glob, os, re, shlex
from concurrent.futures import ThreadPoolExecutor

ORDER = ('samtools', 'bgzip', 'hifiasm', 'minimap2', 'kraken2', 'ragtag.py', 'oatk', 'nhmmscan', 'busco')
WHAT = dict(reads='Reads', assemble='Assembly', screen='Organelle and contaminant screen',
            scaffold='Scaffolding on the EL10.2 chromosomes',
            organelle='Chloroplast and mitochondrion', merge='Final assembly', busco='BUSCO')
# work done inside beetasm, which has no command line of its own
INSIDE = dict(reads='beetasm.py counts the reads. It removes ".part" from the names of files made from a BAM. A FASTQ given as '
                    'input is only checked, and the later steps read it where it is.',
              assemble='beetasm.py then writes the GFA contigs as FASTA.',
              screen='screen.py then calls each contig keep, organelle, contaminant, short or review.',
              scaffold='beetasm.py then removes the "_RagTag" suffix from the sequence names.',
              organelle='organelle.py checks after each Oatk run that both genomes are one complete circle, and turns pt '
                        'to the start and strand of the reference chloroplast, and mt to the first base of cox1 on the '
                        'plus strand, before the alignment.',
              merge='organelle.py joins the nuclear scaffolds, pt and mt into one FASTA and AGP file per assembly.')


def read_log(path):
    """(commands, {tool: version}) recorded in the log of a step"""
    cmds, ver = [], {}
    if os.path.exists(path):
        for l in open(path, errors='replace'):
            m = re.match(r'\[\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\] (\$|version:) (.*)', l)
            if m and m[1] == '$':
                if m[2] not in cmds:         # a requeued job can log a command twice
                    cmds.append(m[2])
            elif m:
                k, v = m[2].split(' ', 1)
                ver[k] = v
    return cmds, ver


def shorten(cmd, places):
    """replace long directories by shell variables; quoted paths are left alone"""
    for var, d in places:
        if shlex.quote(d) == d:
            cmd = re.sub(r'(?<![^\s=])' + re.escape(d) + r'(?=[/\s]|$)', '$' + var, cmd)
    return cmd


def run_command(run, parser):
    """the beetasm command with every setting that differs from its default"""
    files = [o + ' ' + ' '.join(map(shlex.quote, run.c.get(k) or [])) for o, k in (('-b', 'bams'), ('-q', 'fastqs'))
             if run.c.get(k)]
    x = ['beetasm run', '--genome-type ' + run.type] + files + [
         '-p ' + run.pre, '-o ' + shlex.quote(run.out)]
    for k, v in run.c['settings'].items():
        if k in ('genome_type', 'prefix', 'bams', 'fastqs', 'scaffold_on') or v == parser.get_default(k) or (
                k == 'purge_level' and v in (0, 3)):
            continue
        o = '--' + k.replace('_', '-')
        x.append(o if v is True else o + '=' + shlex.quote(str(v)))
    return ' '.join(x)


def collect(run, version_of):
    """{step: commands}, {tool: version}, tools whose version was read now and not when they ran"""
    cmds, seen = {}, {}
    for s in run.steps:
        if s == 'report':
            continue
        c, v = read_log(run.p('logs', s + '.log'))
        cmds[s] = c
        v.setdefault('beetasm', run.c['version'])
        for t, x in v.items():
            seen.setdefault(t, set()).add(x)
    skip = {t for t, k in (('busco', 'skip_busco'), ('oatk', 'skip_organelle'), ('nhmmscan', 'skip_organelle'))
            if run.c.get(k)}
    skip |= set() if run.c['bams'] else {'samtools', 'bgzip'}
    late = [t for t in ORDER if t not in seen and t not in skip]
    with ThreadPoolExecutor(8) as ex:        # some tools start slowly
        for t, x in zip(late, ex.map(version_of, late)):
            seen[t] = {x or 'unknown'}
    ver = {t: ' and '.join(sorted(x)) for t, x in seen.items()}
    if not run.c['skip_busco']:              # programs that BUSCO itself reports
        for f in glob.glob(glob.escape(run.p('05_busco')) + '/*/short_summary*.txt')[:1]:
            t = open(f).read()
            for name, key in (('miniprot', 'miniprot_align'), ('HMMER', 'hmmsearch')):
                m = re.search(key + r': (\S+)', t)
                if m and m[1] != 'None':
                    ver[name] = m[1]
    return cmds, ver, late


def paragraph(run, reads, asm, cmds, ver, lineage, organelles, release='', org=None, oatkdb=''):
    c, inbred = run.c, run.type == 'inbred'
    n, gb = sum(f['reads'] for f in reads['files']), sum(f['bases'] for f in reads['files']) / 1e9
    hif = ' '.join(cmds.get('assemble', []))
    v = lambda t: 'v' + ver.get(t, 'unknown').lstrip('v')
    pct = lambda x: '%g%%' % (100 * x)
    nb, nf, p = len(c['bams']), len(c.get('fastqs') or []), []
    if nb:
        p.append('PacBio HiFi reads of %s were extracted from %d BAM file%s with samtools (%s), keeping reads with a '
                 'predicted accuracy (rq) of at least %s, and compressed with bgzip (%s).' % (
                     run.pre, nb, 's' * (nb > 1), v('samtools'), c['min_rq'], v('bgzip')))
    if nf:
        p.append('%s %d FASTQ file%s as provided, without further filtering.' % (
            'More reads were taken from' if nb else 'PacBio HiFi reads of %s were taken from' % run.pre,
            nf, 's' * (nf > 1)))
    p.append('This gave %s reads and %.1f Gb, about %.0fx of a haploid genome size of %sb.' % (
             '{:,}'.format(n), gb, asm['expected'], re.sub('([kmgKMG])$', lambda m: ' ' + m[1].upper().replace('K', 'k'),
                                                         c['genome_size'])))
    if inbred:
        p.append('Because the plant was treated as inbred (homozygous), the reads were assembled with hifiasm (%s) '
                 'without purging of haplotypic duplications (-l0), and the primary contigs were used.' % v('hifiasm'))
    else:
        p.append('Because the plant was treated as heterozygous, the reads were assembled with hifiasm (%s) with '
                 'purging level -l%d, which gave a primary assembly and two partially phased haplotype assemblies '
                 '(hap1 and hap2) from HiFi reads alone.' % (v('hifiasm'), c['purge_level']))
    if '--hom-cov' in hif:
        p.append('The homozygous read coverage was set to %s (--hom-cov)%s.' % (
            asm['hom_cov'], '' if c['hom_cov'] else ', chosen from the k-mer coverage peaks and the read total'))
    elif asm['hom_cov']:
        p.append('hifiasm determined a homozygous read coverage of %s.' % asm['hom_cov'])
    extra = (['-s %s' % c['similarity']] if c['similarity'] else []) + ([c['hifiasm_args']] if c['hifiasm_args'] else [])
    if extra:
        p.append('Additional hifiasm options were %s.' % ' '.join(extra))
    each = 'The primary contigs were' if inbred else 'The contigs of each haplotype were'
    p.append('%s aligned with minimap2 (%s) to %d beet organelle genomes (%s; -x asm10) and to the EL10.2 '
             'reference genome (GCF_026745355.1; -x asm20), and classified with Kraken2 (%s) against the PlusPFP '
             'database%s.' % (each, v('minimap2'), len(organelles), ', '.join(organelles), v('kraken2'),
                              ' (%s)' % release if release else ''))
    p.append('Contigs were removed as organellar if at least %s of their length aligned to an organelle genome at '
             '90%% identity or higher, and as contaminants if at least %s of their k-mers were assigned to '
             'bacteria, archaea, viruses, fungi or animals, more than five times the plant fraction, and less than %s of their length aligned '
             'to EL10.2. Contigs with mixed evidence were %s.' % (
                 pct(c['organelle_cov']), pct(c['foreign_frac']), pct(c['max_ref_cov']),
                 'also removed' if c['drop_review'] else 'kept and marked for review'))
    if c.get('min_contig'):
        p.append('Contigs of {:,} bp or shorter were also removed.'.format(c['min_contig']))
    p.append('The remaining contigs were ordered and oriented on the nine nuclear chromosomes of EL10.2, without its unplaced and '
             'organelle sequences, with RagTag scaffold (%s; -u, minimap2 '
             'options %s)%s.' % (v('ragtag.py'), c['mm2_params'], '' if inbred else ', separately for each haplotype'))
    if org:
        done = [(k, n) for k, n in (('pt', 'chloroplast'), ('mt', 'mitochondrial')) if org[k]['complete']]
        p.append('Organelle genomes were assembled from the same HiFi reads with Oatk (%s; -k 1001; nhmmscan %s) and '
                 'the OatkDB embryophyta gene profiles (%s).' % (v('oatk'), v('nhmmscan'), oatkdb))
        for k, n in done:
            p.append('The %s genome (%s) was one circle of %s bp, with a syncmer coverage cutoff of %d.' % (
                n, k, '{:,}'.format(org[k]['length']), org[k]['cutoff']))
        if org['pt'].get('rotated'):
            p.append('The chloroplast genome was rotated to the start of the reference %s, the first base of the large '
                     'single-copy region.' % organelles[0])
        if org['mt'].get('rotated'):
            p.append('The mitochondrial genome was rotated to start at the first base of cox1 on the plus strand, a '
                     'convention of beetasm.')
        if done:
            p.append('%s merged with the nuclear scaffolds to give the final assembly%s.' % (
                'Both were' if len(done) == 2 else 'It was', '' if inbred else ' of each haplotype'))
    if not c['skip_busco']:
        dep = ['%s %s' % (t, v(t)) for t in ('miniprot', 'HMMER') if t in ver]
        p.append('Gene completeness was assessed with BUSCO (%s%s) in genome mode with the %s gene set, on %s.' % (
            v('busco'), '; ' + ', '.join(dep) if dep else '', lineage,
            'the screened contigs' if inbred else 'the unscreened primary contigs and the screened contigs of each '
            'haplotype'))
    p.append('All steps were run with the beetasm pipeline (%s).' % v('beetasm'))
    return ' '.join(p)


def section(run, reads, asm, lineage, organelles, resources, home, parser, version_of, org=None, oatkdb=''):
    cmds, ver, late = collect(run, version_of)
    f = os.path.join(resources, 'kraken2', 'release.txt')
    release = open(f).read().strip() if os.path.exists(f) else ''
    L = ['## Procedure', '', paragraph(run, reads, asm, cmds, ver, lineage, organelles, release, org, oatkdb), '']
    if late:
        L += ['The logs of this run have no version of %s; the installed version was read when this report was '
              'made.' % ', '.join(late), '']
    L += ['| Software | Version |', '|---|---|'] + [
        '| %s | %s |' % (t, ver[t]) for t in ('beetasm',) + ORDER + ('miniprot', 'HMMER') if t in ver] + ['']
    places = [('OUT', run.out), ('RES', resources)]
    L += ['## Commands', '', 'The whole run (add `--slurm` to submit it as jobs):', '', '```bash',
          run_command(run, parser), '```', '',
          'It ran these commands, copied from `logs/`. The tools are in `%s/envs`. For the commands below:' % home,
          '', '```bash'] + ['%s=%s' % (k, shlex.quote(d)) for k, d in places] + ['```', '']
    for i, (s, c) in enumerate(cmds.items(), 1):
        kind, _, arg = s.partition('.')
        if (kind == 'busco' and run.c['skip_busco']) or (kind == 'organelle' and run.c['skip_organelle']):
            continue
        L += ['**%d. %s%s** (`%s`)' % (i, WHAT[kind], ', ' + arg if arg else '', s), '']
        L += (['```bash'] + [shorten(x, places) for x in c] + ['```', '']) if c else ([] if kind in ('merge', 'reads') else ['No commands found in its log.', ''])
        if kind in INSIDE:
            L += [INSIDE[kind], '']
    return L
