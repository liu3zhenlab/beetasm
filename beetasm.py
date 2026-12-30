#!/usr/bin/env python3
"""beetasm: assembly of beet genomes from PacBio HiFi reads (BAM or FASTQ).

reads -> hifiasm (two haplotypes, or one assembly for an inbred) -> organelle/contaminant screen
    -> RagTag on the EL10.2 chromosomes -> merged with pt and mt, which Oatk assembles from the reads
    + BUSCO + report.  Runs locally or as linked SLURM jobs; resumable.
"""
import argparse, collections, glob, gzip, json, math, os, re, shlex, shutil, subprocess, sys, time, zipfile

VERSION = '0.6.0'
HOME = os.path.dirname(os.path.realpath(__file__))
RES = os.environ.get('BEETASM_RESOURCES', os.path.join(HOME, 'resources'))
LINEAGE = 'eudicotyledons_odb12'
KRAKEN_TAR = 'k2_pluspfp_16gb_20250402.tar.gz'
KRAKEN_SIZE = 11279289796
ORGANELLES = 'KR230391.1,NC_002511.2,NC_015099.1,FP885834.1,BA000024.1'
EL10_ZIP = ('https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_026745355.1/download'
            '?include_annotation_type=GENOME_FASTA')
OATKDB = 'v20230921'
OATKDB_URL = 'https://raw.githubusercontent.com/c-zhou/OatkDB/main/%s/' % OATKDB
OATKDB_FILES = ['embryophyta_%s.fam%s' % (o, x) for o in ('mito', 'pltd') for x in ('', '.h3f', '.h3i', '.h3m', '.h3p')]
# where pt and mt start: the reference and the first and last base (1-based, plus strand) to look for
START = dict(pt=('KR230391.1', 1, 3100), mt=('NC_002511.2', 238654, 240228))      # mt: the cox1 gene
EL10_URL = ('https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/026/745/355/GCF_026745355.1_EL10.2/'
            'GCF_026745355.1_EL10.2_genomic.fna.gz')

# step: (depends on, cpus, memory, time limit)
STEPS = collections.OrderedDict([
    ('reads',         ((), 8, '8G', '6:00:00')),
    ('assemble',      (('reads',), 24, '64G', '1-00:00:00')),
    ('screen.hap1',   (('assemble',), 16, '48G', '3:00:00')),
    ('screen.hap2',   (('assemble',), 16, '48G', '3:00:00')),
    ('scaffold.hap1', (('screen.hap1',), 16, '64G', '4:00:00')),
    ('scaffold.hap2', (('screen.hap2',), 16, '64G', '4:00:00')),
    ('organelle',     (('assemble',), 16, '64G', '6:00:00')),
    ('merge',         (('scaffold.hap1', 'scaffold.hap2', 'organelle'), 1, '8G', '0:30:00')),
    ('busco.primary', (('assemble',), 16, '48G', '4:00:00')),
    ('busco.hap1',    (('screen.hap1',), 16, '48G', '4:00:00')),
    ('busco.hap2',    (('screen.hap2',), 16, '48G', '4:00:00')),
    ('report',        (('merge', 'busco.primary', 'busco.hap1', 'busco.hap2'),
                       1, '4G', '0:30:00')),
])
# an inbred has one assembly instead of two haplotypes
INBRED_STEPS = collections.OrderedDict([
    ('reads',            STEPS['reads']),
    ('assemble',         STEPS['assemble']),
    ('screen.primary',   STEPS['screen.hap1']),
    ('scaffold.primary', (('screen.primary',),) + STEPS['scaffold.hap1'][1:]),
    ('organelle',        STEPS['organelle']),
    ('merge',            (('scaffold.primary', 'organelle'),) + STEPS['merge'][1:]),
    ('busco.primary',    (('screen.primary',),) + STEPS['busco.hap1'][1:]),
    ('report',           (('merge', 'busco.primary'),) + STEPS['report'][1:]),
])
# programs whose versions are written to the log of each step
STEP_TOOLS = dict(reads=['samtools', 'bgzip'], assemble=['hifiasm'], screen=['minimap2', 'kraken2'],
                  scaffold=['ragtag.py', 'minimap2'], organelle=['oatk', 'nhmmscan', 'minimap2'], merge=[],
                  busco=['busco'], report=[])
# which step a setting first affects
AFFECTS = dict(prefix='reads', bams='reads', fastqs='reads', min_rq='reads', genome_size='assemble', hom_cov='assemble',
               purge_level='assemble', similarity='assemble', hifiasm_args='assemble',
               organelle_cov='screen', foreign_frac='screen', max_ref_cov='screen', max_removed='screen',
               drop_review='screen', min_contig='screen', mm2_params='scaffold', scaffold_on='scaffold', oatk_cov='organelle', skip_organelle='organelle',
               skip_busco='busco')
# settings that older versions did not record, with the value they stood for
OLD_SETTINGS = dict(genome_type='heterozygous', scaffold_on='all EL10.2 sequences', oatk_cov=0, skip_organelle=False,
                    min_contig=0, fastqs=[])

# output folders are numbered in the order of the steps; runs started before 0.6.0 (layout 1) keep their old names
LAYOUT = 2
OLD_DIRS = {'05_organelle': '04_organelle', '06_final': '05_final', '07_busco': '05_busco', '08_report': '06_report'}


def folder(name, layout=LAYOUT):
    return name if layout >= 2 else OLD_DIRS.get(name, name)


def steps_of(genome_type):
    return INBRED_STEPS if genome_type == 'inbred' else STEPS


def die(msg):
    sys.exit('beetasm: error: ' + msg)


def say(msg):
    print(time.strftime('[%F %T] ') + msg, flush=True)


# ---------------------------------------------------------------- tools
def env_bin(kind):
    """bin directory of the 'asm' or 'busco' environment ('' = use PATH)"""
    conf = os.path.join(HOME, 'tools.conf')
    if os.path.exists(conf):
        for l in open(conf):
            l = l.split('#')[0].strip()
            if '=' in l:
                k, v = (i.strip() for i in l.split('=', 1))
                if k == kind and v:
                    return ':'.join(os.path.join(i, 'bin') for i in v.split(':'))
    d = os.path.join(HOME, 'envs', kind, 'bin')
    return d if os.path.exists(os.path.join(HOME, 'envs', kind, '.complete')) else ''


def moved(kind):
    """the directory an environment was installed in, if the package was moved since (conda paths are fixed)"""
    d = os.path.join(HOME, 'envs', kind)
    f = os.path.join(d, '.complete')
    if not env_bin(kind).startswith(d) or not os.path.exists(f):
        return ''
    was = open(f).read().strip()
    return was if was and was != d else ''


def tool_env(kind):
    e = dict(os.environ)
    b = env_bin(kind)
    if b:
        e['PATH'] = b + ':' + e['PATH']
    for k in ('PYTHONPATH', 'PYTHONHOME', 'PERL5LIB'):   # user settings that can break conda tools
        e.pop(k, None)
    e['PYTHONNOUSERSITE'] = '1'
    return e


def sh(cmd, kind='asm', stderr=None, show=None):
    """run a bash command line; stop the pipeline step if any part fails"""
    say(show or '$ ' + cmd)
    r = subprocess.run(['bash', '-o', 'pipefail', '-ec', cmd], env=tool_env(kind), stderr=stderr)
    if r.returncode:
        die('command failed (exit %d): %s' % (r.returncode, cmd))


def version_args(tool):
    return ['-h'] if tool == 'nhmmscan' else ['--version']       # nhmmscan has no --version


def version_of(tool):
    kind = [k for k, v in TOOLS.items() if tool in v][0]
    p = shutil.which(tool, path=tool_env(kind)['PATH'])
    if not p:
        return None
    try:
        r = subprocess.run([p] + version_args(tool), env=tool_env(kind), stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True)
    except OSError:
        return None
    m = re.search(r'\d+\.\d[\w.-]*', r.stdout)
    return m[0] if m and not r.returncode else None


q = shlex.quote
TOOLS = dict(asm=['samtools', 'bgzip', 'hifiasm', 'minimap2', 'kraken2', 'ragtag.py'], busco=['busco'],
             oatk=['oatk', 'nhmmscan'])


# ---------------------------------------------------------------- resources
def res(*p):
    return os.path.join(RES, *p)


def ref_fasta():
    return res('EL10.2', 'EL10.2v1.fasta')


def chr_fasta():
    """the nuclear chromosomes of EL10.2: the only sequences used for scaffolding"""
    return res('EL10.2', 'EL10.2v1.nuclear_chr.fasta')


def make_chr_fasta():
    if os.path.exists(chr_fasta()):
        return
    part = chr_fasta() + '.%d.part' % os.getpid()
    try:
        with open(part, 'w') as f:
            for n, s in fasta(ref_fasta()):
                if re.fullmatch(r'chr\d+', n):
                    write_fasta(f, n, s)
    except OSError as e:
        die('cannot write %s (%s); the owner of the resources should run "beetasm setup"' % (chr_fasta(), e.strerror))
    os.rename(part, chr_fasta())


def lineage_dir():
    return res('busco_downloads', 'lineages', LINEAGE)


def ref_table():
    """[(accession, name, length)] of the EL10.2 sequences"""
    rows = [l.split() for l in open(os.path.join(HOME, 'data', 'EL10.2.names.tsv')) if l[0] != '#']
    return [(a, n, int(x)) for a, n, x in rows]


def fasta(path):
    op = gzip.open if path.endswith('.gz') else open
    name, buf = None, []
    with op(path, 'rt') as f:
        for l in f:
            if l[0] == '>':
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = l[1:].split()[0], []
            else:
                buf.append(l.strip())
    if name is not None:
        yield name, ''.join(buf)


def is_gzip(path):
    with open(path, 'rb') as f:
        return f.read(2) == b'\x1f\x8b'


def check_input(path, kind):
    """stop early if a reads file is clearly not of the type it was given as ('bam' or 'fastq')"""
    if not os.path.isfile(path):
        die('no such file: ' + path)
    try:
        with (gzip.open if is_gzip(path) else open)(path, 'rb') as f:
            h = f.read(4)
    except (OSError, EOFError):
        die('cannot be read as a gzip file: ' + path)
    if kind == 'fastq' and h[:1] != b'@':
        what = ('empty' if not h else 'a BAM file; use --bam' if h[:3] == b'BAM' else
                'FASTA, which has no base qualities' if h[:1] == b'>' else 'something else')
        die('--fastq needs a plain or gzip-compressed FASTQ file, but %s is %s' % (path, what))
    if kind == 'bam' and h[:1] == b'@' and h[3:4] != b'\t':     # a SAM header starts with e.g. "@HD<tab>"
        die('%s looks like FASTQ; use --fastq' % path)


# checks a four-line FASTQ and prints the number of reads and bases
COUNT_FASTQ = r"""
function bad(m) { print "FASTQ line " NR ": " m > "/dev/stderr"; e = 1; exit 1 }
i % 4 == 0 && /^\r?$/ { next }
{ i++ }
i % 4 == 1 && !/^@/ { bad("a read name starting with @ was expected") }
i % 4 == 2 { sub(/\r$/, ""); l = length($0); n++; b += l }
i % 4 == 3 && !/^\+/ { bad("a line starting with + was expected (each read must have four lines)") }
i % 4 == 0 { sub(/\r$/, ""); if (length($0) != l) bad("sequence and quality differ in length") }
END { if (e) exit 1; if (i % 4) bad("the file ends inside a read"); print n + 0, b + 0 }
"""


def write_fasta(f, name, seq):
    f.write('>%s\n' % name)
    for i in range(0, len(seq), 100):
        f.write(seq[i:i + 100] + '\n')


def resource_problems(deep=False):
    bad = []
    if not os.path.exists(ref_fasta()):
        bad.append('EL10.2 reference missing: ' + ref_fasta())
    elif deep and {n: len(s) for n, s in fasta(ref_fasta())} != {n: x for _, n, x in ref_table()}:
        bad.append('EL10.2 reference does not have the expected sequence names and lengths')
    o = res('organelles', 'organelles.fasta')
    if not os.path.exists(o) or {n for n, _ in fasta(o)} != set(ORGANELLES.split(',')):
        bad.append('organelle genomes missing or incomplete: ' + o)
    for f in ('hash.k2d', 'opts.k2d', 'taxo.k2d', 'ktaxonomy.tsv'):
        if not os.path.exists(res('kraken2', f)):
            bad.append('Kraken2 database file missing: ' + res('kraken2', f))
    miss = [f for f in OATKDB_FILES if not os.path.exists(res('oatkdb', f))]
    if miss:
        bad.append('Oatk gene database incomplete: %s: %s' % (res('oatkdb'), ' '.join(miss)))
    if not os.path.exists(os.path.join(lineage_dir(), 'dataset.cfg')):
        bad.append('BUSCO lineage missing: ' + lineage_dir())
    return bad


def fetch(url, out, tries=3):
    sh('curl -fL -sS --connect-timeout 30 --retry %d --retry-delay 20 -C - -o %s %s'
       % (tries, q(out + '.part'), q(url)))
    os.rename(out + '.part', out)


def get_ref(a):
    src = a.ref
    if not src:
        src = res('EL10.2', 'download.fna')
        z = src + '.zip'
        try:
            if not os.path.exists(z):
                sh('curl -fL -sS --connect-timeout 30 --retry 3 --retry-delay 20 -o %s %s'
                   % (q(z + '.part'), q(EL10_ZIP)))      # this service cannot resume a partial file
                os.rename(z + '.part', z)
            with zipfile.ZipFile(z) as f:
                m = [n for n in f.namelist() if n.endswith('.fna')][0]
                with f.open(m) as i, open(src, 'wb') as o:
                    shutil.copyfileobj(i, o)
        except (SystemExit, zipfile.BadZipFile, IndexError):
            say('NCBI Datasets did not work; trying the NCBI file server')
            src += '.gz'
            fetch(EL10_URL, src)
    want = {}
    for acc, n, x in ref_table():
        want[acc] = want[n] = (n, x)
    got = {}
    for c, s in fasta(src):
        if c in want:
            n, x = want[c]
            if len(s) != x:
                die('%s has length %d, expected %d' % (c, len(s), x))
            got[n] = s
    miss = [n for _, n, _ in ref_table() if n not in got]
    if miss:
        die('sequences missing from the reference: ' + ' '.join(miss))
    with open(ref_fasta() + '.part', 'w') as f:
        for _, n, _ in ref_table():
            write_fasta(f, n, got[n])
    os.rename(ref_fasta() + '.part', ref_fasta())
    for f in glob.glob(glob.escape(res('EL10.2')) + '/download.fna*'):
        os.remove(f)


def get_organelles(a):
    o = res('organelles', 'organelles.fasta')
    if a.organelles:
        shutil.copy(a.organelles, o)
    else:
        fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s'
              '&rettype=fasta&retmode=text' % ORGANELLES, o)


def get_kraken(a):
    files = ('opts.k2d', 'taxo.k2d', 'ktaxonomy.tsv', 'inspect.txt', 'hash.k2d')     # hash.k2d last
    if a.kraken:
        for f in files:
            if os.path.exists(os.path.join(a.kraken, f)):
                shutil.copy(os.path.join(a.kraken, f), res('kraken2', f + '.part'))
                os.rename(res('kraken2', f + '.part'), res('kraken2', f))
        if os.path.exists(os.path.join(a.kraken, 'release.txt')):
            shutil.copy(os.path.join(a.kraken, 'release.txt'), res('kraken2'))
        return
    tar, tmp = res(KRAKEN_TAR), res('kraken2.part')
    if not os.path.exists(tar):
        fetch('https://genome-idx.s3.amazonaws.com/kraken/' + KRAKEN_TAR, tar)
    if os.path.getsize(tar) != KRAKEN_SIZE:
        die('unexpected size of %s; delete it and rerun' % tar)
    os.makedirs(tmp, exist_ok=True)
    sh('tar -xzf %s -C %s' % (q(tar), q(tmp)))
    for f in files:
        os.rename(os.path.join(tmp, f), res('kraken2', f))
    open(res('kraken2', 'release.txt'), 'w').write(KRAKEN_TAR.replace('.tar.gz', '') + '\n')
    shutil.rmtree(tmp)
    os.remove(tar)


def get_oatkdb(a):
    for f in OATKDB_FILES:
        if a.oatkdb:
            shutil.copy(os.path.join(a.oatkdb, f), res('oatkdb', f))
        elif not os.path.exists(res('oatkdb', f)):
            fetch(OATKDB_URL + f, res('oatkdb', f))


def get_busco(a):
    if a.busco:
        shutil.copytree(a.busco, lineage_dir(), dirs_exist_ok=True)
    else:
        sh('timeout 1h busco --download %s --download_path %s --opt-out-run-stats'
           % (LINEAGE, q(res('busco_downloads'))), 'busco')


def cmd_setup(a):
    """fill the resource directory: copy local files where given, otherwise download"""
    for d in ('EL10.2', 'organelles', 'kraken2', 'oatkdb', 'busco_downloads/lineages'):
        os.makedirs(res(d), exist_ok=True)
    for what, target, get in (
            ('EL10.2 reference', ref_fasta(), get_ref),
            ('organelle genomes', res('organelles', 'organelles.fasta'), get_organelles),
            ('Kraken2 database (16 GB)', res('kraken2', 'hash.k2d'), get_kraken),
            ('Oatk gene database', res('oatkdb', OATKDB_FILES[-1]), get_oatkdb),
            ('BUSCO lineage ' + LINEAGE, os.path.join(lineage_dir(), 'dataset.cfg'), get_busco)):
        if os.path.exists(target):
            say(what + ': already there')
            continue
        say(what)
        try:                                 # one unavailable server should not block the others
            get(a)
        except (SystemExit, OSError) as e:
            say('FAILED: %s: %s' % (what, e))
    bad = resource_problems(deep=True)
    if os.path.exists(ref_fasta()):
        make_chr_fasta()
    if bad:
        die('setup is incomplete; run it again to retry the missing parts:\n  ' + '\n  '.join(bad))
    say('all resources are ready in ' + RES)


def cmd_check(a):
    ok = True
    for kind, names in TOOLS.items():
        if moved(kind):
            ok = False
            print('envs/%s was installed in %s and does not work after a move; delete it and run install.sh'
                  % (kind, moved(kind)))
        if not env_bin(kind):
            print('note: envs/%s is not (completely) installed; using programs on PATH' % kind)
        for t in names:
            p = shutil.which(t, path=tool_env(kind)['PATH'])
            v = ''
            if p:
                try:
                    r = subprocess.run([p] + version_args(t), env=tool_env(kind), stdout=subprocess.PIPE,
                                       stderr=subprocess.STDOUT, universal_newlines=True)
                    v = ([l for l in r.stdout.splitlines() if re.search(r'\d\.\d', l)] or
                         r.stdout.strip().splitlines() or ['?'])[0]
                    if r.returncode:
                        ok, v = False, 'DOES NOT RUN: ' + v
                except OSError as e:         # e.g. a script whose interpreter has gone
                    ok, v = False, 'DOES NOT RUN: %s (was the package moved?)' % e.strerror
            else:
                ok = False
            print('%-10s %-60s %s' % (t, p or 'NOT FOUND', v), flush=True)
    bad = resource_problems(deep=True)
    print('\n'.join(bad) if bad else 'resources  complete: ' + RES)
    sys.exit(0 if ok and not bad else 1)


# ---------------------------------------------------------------- small calculations
def size(s):
    m = re.fullmatch(r'([\d.]+)([kmgKMG]?)', str(s))
    if not m:
        die('cannot read size: %s' % s)
    return int(float(m[1]) * dict(k=1e3, m=1e6, g=1e9).get(m[2].lower(), 1))


def choose_hom(peak_hom, peak_het, bases, genome):
    """Pick the homozygous coverage.

    In very heterozygous genomes the strongest k-mer peak is the heterozygous one, and hifiasm can
    take it for the homozygous one. The expected value is bases / haploid genome size. The observed
    peak nearest to it is chosen, or twice a peak if none is close. Returns (chosen, expected)."""
    expected = bases / genome
    off = lambda c: abs(math.log(c / expected))
    seen = [p for p in (peak_hom, peak_het) if p and p > 0]
    if not seen:
        return None, expected
    best = min(seen, key=off)
    if off(best) > math.log(1.4):            # no observed peak fits: only the het peak was found
        best = min(seen + [2 * p for p in seen], key=off)
    return best, expected


def half_peak(peaks, expected):
    """True if a k-mer peak lies near half the expected coverage (heterozygous sites)"""
    return any(p > 0 and abs(math.log(2 * p / expected)) < math.log(1.25) for p in peaks or ())


def parse_hifiasm(text):
    peaks = re.findall(r'\[M::ha_pt_gen\] peak_hom: (-?\d+); peak_het: (-?\d+)', text)
    used = re.findall(r'homozygous read coverage threshold: (\d+)', text)
    return (tuple(map(int, peaks[-1])) if peaks else None), (int(used[-1]) if used else None)


def stats(lengths):
    L = sorted(lengths, reverse=True)
    tot, run = sum(L), 0
    for i, x in enumerate(L, 1):
        run += x
        if run * 2 >= tot:
            return dict(contigs=len(L), total=tot, N50=x, L50=i, longest=L[0])
    return dict(contigs=0, total=0, N50=0, L50=0, longest=0)


# ---------------------------------------------------------------- steps
class Run:
    def __init__(self, out):
        self.out = os.path.abspath(out)
        self.c = json.load(open(os.path.join(self.out, 'config.json')))
        self.pre = self.c['prefix']
        self.type = self.c.get('genome_type', 'heterozygous')    # runs of version 0.1.0 have no type
        self.steps = steps_of(self.type)
        self.asms = ('primary',) if self.type == 'inbred' else ('hap1', 'hap2')
        self.t = int(os.environ.get('SLURM_CPUS_PER_TASK') or self.c['threads'])

    def folder(self, name):
        return folder(name, self.c.get('layout', 1))

    def p(self, name, *x):
        return os.path.join(self.out, self.folder(name), *x)

    def d(self, name):
        os.makedirs(self.p(name), exist_ok=True)
        return self.p(name)

    # 1 ---- reads: BAM to FASTQ; a FASTQ is checked and used where it is
    def reads(self):
        d, info, warn = self.d('01_reads'), [], []
        for i, b in enumerate(self.c['bams'], 1):
            fq = '%s/%s.%d.fastq.gz' % (d, self.pre, i)
            cnt = fq + '.count'
            sh('samtools quickcheck -u ' + q(b))
            # keep HiFi reads (rq >= min_rq); reads without an rq tag are kept
            sh("samtools view -@ 2 -u -e '![rq] || [rq]>=%s' %s | samtools fastq -@ 2 - "
               "| tee >(awk 'NR%%4==2{n++;b+=length($0)}END{print n+0,b+0}' > %s) | bgzip -l 4 -@ %d > %s"
               % (self.c['min_rq'], q(b), q(cnt), self.t, q(fq + '.part')))
            for _ in range(60):              # awk finishes just after the pipe closes
                if os.path.exists(cnt) and open(cnt).read().strip():
                    break
                time.sleep(1)
            n, bases = map(int, open(cnt).read().split())
            os.remove(cnt)
            if not n:
                die('no reads passed the filter in ' + b)
            os.rename(fq + '.part', fq)
            info.append(dict(file=b, fastq=fq, reads=n, bases=bases))
        for b in self.c.get('fastqs', []):
            cnt = d + '/fastq.count'
            sh("%s %s | LC_ALL=C awk %s > %s" % ('gzip -cd' if is_gzip(b) else 'cat', q(b), q(COUNT_FASTQ), q(cnt)),
               show='check and count the reads of ' + q(b))
            n, bases = map(int, open(cnt).read().split())
            os.remove(cnt)
            if not n:
                die('no reads in ' + b)
            info.append(dict(file=b, fastq=b, reads=n, bases=bases))
        for f in info:
            say('%s: %d reads, %.2f Gb' % (os.path.basename(f['file']), f['reads'], f['bases'] / 1e9))
            if f['bases'] < 1000 * f['reads']:
                warn.append('the reads of %s are only %.0f bp long on average; are they PacBio HiFi reads?'
                            % (os.path.basename(f['file']), f['bases'] / f['reads']))
        for w in warn:
            say('WARNING: ' + w)
        json.dump(dict(id=time.time(), files=info, warnings=warn), open(d + '/reads.json', 'w'), indent=1)

    # 2 ---- assembly
    def assemble(self):
        d, c = self.d('02_hifiasm'), self.c
        rd = json.load(open(self.p('01_reads', 'reads.json')))
        bases, genome = sum(f['bases'] for f in rd['files']), size(c['genome_size'])
        asm = d + '/' + self.pre
        # saved corrections belong to one read set: remove them if the reads were remade
        idf = d + '/bins.id'
        if not os.path.exists(idf) or open(idf).read() != str(rd['id']):
            for f in glob.glob(glob.escape(asm) + '.*.bin') + glob.glob(glob.escape(d) + '/run*.log'):
                os.remove(f)
            open(idf, 'w').write(str(rd['id']))

        def hifiasm(hom):
            n = len(glob.glob(glob.escape(d) + '/run*.log')) + 1
            log = '%s/run%02d.log' % (d, n)
            sh('hifiasm -o %s -t %d -l%d%s%s %s %s 2> %s' % (
                q(asm), self.t, c['purge_level'], ' -s %s' % c['similarity'] if c['similarity'] else '',
                ' --hom-cov %d' % hom if hom else '', c['hifiasm_args'],
                ' '.join(q(f['fastq']) for f in rd['files']), q(log)))
            # with -l0 and --hom-cov, hifiasm does not print the coverage
            return parse_hifiasm(open(log).read())[1] or hom or None

        used = hifiasm(c['hom_cov'])
        peaks = None                         # a resumed run has no peaks in its last log
        for f in sorted(glob.glob(glob.escape(d) + '/run*.log')):
            peaks = parse_hifiasm(open(f).read())[0] or peaks
        hom, expected = choose_hom(*(peaks or (0, 0)), bases, genome)
        warn = []
        if c['hom_cov']:
            hom = c['hom_cov']
        elif hom is None:
            warn.append('no k-mer peak found; homozygous coverage was left to hifiasm')
        elif used is None or abs(used - hom) > .15 * hom:
            say('hifiasm used homozygous coverage %s, but %d fits the data: rerunning (saved '
                'corrections are reused)' % (used, hom))
            used = hifiasm(hom)
        if hom and not .7 <= hom / expected <= 1.4:
            warn.append('homozygous coverage %d is far from the %.0f expected from the read total and '
                        '--genome-size %s; check both' % (hom, expected, c['genome_size']))
        if expected < 25:
            warn.append('only about %.0fx coverage; at least 30x is advised' % expected)
        if self.type == 'inbred' and half_peak(peaks, expected):
            warn.append('the reads have a k-mer peak at half the expected coverage, a sign of a heterozygous '
                        'genome; --genome-type heterozygous may be the right choice')
        st = {}
        gfa = [('primary', 'p_ctg')]
        if self.type != 'inbred':
            gfa += [('hap1', 'hap1.p_ctg'), ('hap2', 'hap2.p_ctg')]
        for k, g in gfa:
            fa, L = '%s.%s.fasta' % (asm, k), []
            with open('%s.bp.%s.gfa' % (asm, g)) as f, open(fa + '.part', 'w') as o:
                for l in f:
                    if l[0] == 'S':
                        x = l.split('\t', 3)
                        write_fasta(o, x[1], x[2].strip())
                        L.append(len(x[2].strip()))
            if not L:
                die('hifiasm produced no %s contigs' % k)
            os.rename(fa + '.part', fa)
            st[k] = stats(L)
        if self.type == 'inbred' and st['primary']['total'] > 1.3 * genome:
            warn.append('the assembly is %.0f Mb, much more than --genome-size %s: both haplotypes may be '
                        'present, and --genome-type heterozygous may be the right choice'
                        % (st['primary']['total'] / 1e6, c['genome_size']))
        json.dump(dict(bases=bases, peaks=peaks, expected=round(expected, 1), hom_cov=used,
                       warnings=warn, stats=st), open(d + '/assembly.json', 'w'), indent=1)
        for w in warn:
            say('WARNING: ' + w)

    # 3 ---- organelle and contaminant screen
    def screen(self, hap):
        from screen import classify
        d, c = self.d('03_screen'), self.c
        fa, out = self.p('02_hifiasm', '%s.%s.fasta' % (self.pre, hap)), '%s/%s.%s' % (d, self.pre, hap)
        sh('minimap2 -c -x asm10 -N 50 -p 0.1 -t %d %s %s > %s.organelle.paf'
           % (self.t, q(res('organelles', 'organelles.fasta')), q(fa), q(out)))
        sh('minimap2 -x asm20 -t %d %s %s > %s.ref.paf' % (self.t, q(ref_fasta()), q(fa), q(out)))
        sh('kraken2 --db %s --threads %d --output %s.kraken.out --report %s.kraken.report %s'
           % (q(res('kraken2')), self.t, q(out), q(out), q(fa)))
        r = classify(fa, out + '.organelle.paf', out + '.ref.paf', out + '.kraken.out',
                     res('kraken2', 'ktaxonomy.tsv'), out, c['organelle_cov'], c['foreign_frac'],
                     c['max_ref_cov'], c['drop_review'], c.get('min_contig', 0))
        json.dump(r, open(out + '.screen.json', 'w'), indent=1)
        for k, v in r['calls'].items():
            say('%s %s: %d contigs, %d bp' % (hap, k, v[0], v[1]))
        lim = size(c['max_removed'])
        if r['removed_bp'] > lim or r['big_removed']:
            die('the screen would remove %d bp from %s (limit %d); contigs over 1 Mb: %s\n'
                'Look at %s.screen.tsv. If the calls are right, raise --max-removed and use --redo screen.'
                % (r['removed_bp'], hap, lim, r['big_removed'] or 'none', out))

    # 4 ---- scaffolding
    def scaffold(self, hap):
        d = self.d('04_scaffold')
        rt, out = '%s/ragtag.%s' % (d, hap), '%s/%s.%s.scaffold' % (d, self.pre, hap)
        if os.path.isdir(rt):                # RagTag would silently reuse older alignments
            shutil.rmtree(rt)
        sh('ragtag.py scaffold %s %s -u -t %d -o %s --mm2-params %s' % (
            q(chr_fasta()), q(self.p('03_screen', '%s.%s.clean.fasta' % (self.pre, hap))),
            self.t, q(rt), q(self.c['mm2_params'])))
        L = {}
        with open(out + '.fasta', 'w') as o:
            for n, s in fasta(rt + '/ragtag.scaffold.fasta'):
                n = re.sub('_RagTag$', '', n)
                L[n] = len(s)
                write_fasta(o, n, s)
        placed = 0                           # contig bases in chromosomes, without gaps
        with open(rt + '/ragtag.scaffold.agp') as f, open(out + '.agp', 'w') as o:
            for l in f:
                x = l.split('\t')
                x[0] = re.sub('_RagTag$', '', x[0])
                o.write('\t'.join(x))
                if l[0] != '#' and x[0].startswith('chr') and x[4] == 'W':
                    placed += int(x[2]) - int(x[1]) + 1
        h, v = [l.split() for l in open(rt + '/ragtag.scaffold.stats')][:2]
        json.dump(dict(lengths=L, chr_bp=placed, ragtag=dict(zip(h, map(int, v)))), open(out + '.json', 'w'), indent=1)

    # 5 ---- chloroplast and mitochondrion, from the reads
    def organelle(self):
        from organelle import oatk_contigs, paf_summary, problem, rotate
        if self.c['skip_organelle']:
            return say('skipped')
        d = self.d('05_organelle')
        for f in glob.glob(glob.escape(d) + '/*'):          # results of an earlier attempt
            shutil.rmtree(f) if os.path.isdir(f) else os.remove(f)
        asm = json.load(open(self.p('02_hifiasm', 'assembly.json')))
        reads = ' '.join(q(f['fastq']) for f in json.load(open(self.p('01_reads', 'reads.json')))['files'])
        nuclear = asm['hom_cov'] or asm['expected']
        # Oatk advises a cutoff of 5-10 times the nuclear coverage; others are tried if a circle is not complete
        cuts = [self.c['oatk_cov']] if self.c['oatk_cov'] else [max(10, round(i * nuclear)) for i in (6, 4, 9)]
        best = {}                            # organelle: (problem, cutoff, contigs)
        for c in cuts:
            o = '%s/oatk_c%d' % (d, c)
            os.makedirs(o)
            sh('oatk -k 1001 -c %d -t %d -m %s -p %s -o %s %s' % (
                c, self.t, q(res('oatkdb', 'embryophyta_mito.fam')), q(res('oatkdb', 'embryophyta_pltd.fam')),
                q(o + '/' + self.pre), reads), 'oatk')
            for tmp in glob.glob(glob.escape(o) + '/tmp_*'):
                shutil.rmtree(tmp)
            for k, x in (('pt', 'pltd'), ('mt', 'mito')):
                ctg = oatk_contigs('%s/%s.%s.ctg.fasta' % (o, self.pre, x))
                p = problem(k, ctg)
                say('cutoff %d, %s: %s' % (c, k, p or 'one circle of %d bp' % len(ctg[0][0])))
                if k not in best or (best[k][0] and not p):
                    best[k] = (p, c, ctg)
            if not any(b[0] for b in best.values()):
                break
        refs, info, warn = dict(fasta(res('organelles', 'organelles.fasta'))), {}, []
        for k, (p, c, ctg) in best.items():
            info[k] = dict(complete=not p, problem=p, cutoff=c)
            if p:
                warn.append('no complete %s genome (%s); it is not in the final assembly, see %s/' % (
                    k, p, self.folder('05_organelle')))
                continue
            s = ctg[0][0]
            ref, a, b = START[k]
            r = rotate(s, refs[ref][a - 1:b])
            if r is None:
                warn.append('%s was not found in %s, which keeps the start and strand given by Oatk' % (
                    'the start of the reference chloroplast' if k == 'pt' else 'cox1', k))
            info[k]['rotated'] = r is not None
            s = r or s
            fa = '%s/%s.%s.fasta' % (d, self.pre, k)
            with open(fa, 'w') as f:
                write_fasta(f, k, s)
            sh('minimap2 -c -x asm10 -N 50 -p 0.05 -t %d %s %s > %s.ref.paf' % (
                self.t, q(res('organelles', 'organelles.fasta')), q(fa), q(fa[:-6])))
            hits = paf_summary(fa[:-6] + '.ref.paf')
            info[k].update(length=len(s), depth=round(ctg[0][2]), refs=hits)
            if not hits or hits[0][3] < .5:
                warn.append('%s aligns poorly to the known beet organelle genomes' % k)
        for w in warn:
            say('WARNING: ' + w)
        json.dump(dict(info=info, warnings=warn, tried=cuts), open(d + '/organelle.json', 'w'), indent=1)

    # 6 ---- final assembly: nuclear scaffolds with pt and mt
    def merge(self):
        from organelle import merge
        d, org = self.d('06_final'), collections.OrderedDict()
        for f in glob.glob(glob.escape(d) + '/*'):
            os.remove(f)
        if not self.c['skip_organelle']:
            info = json.load(open(self.p('05_organelle', 'organelle.json')))['info']
            for k in ('pt', 'mt'):
                if info[k]['complete']:
                    org.update(fasta(self.p('05_organelle', '%s.%s.fasta' % (self.pre, k))))
        r = {}
        for h in self.asms:
            x = self.p('04_scaffold', '%s.%s.scaffold' % (self.pre, h))
            r[h] = merge(x + '.fasta', x + '.agp', org, '%s/%s.%s.final' % (d, self.pre, h))
            say('%s: %d sequences, %d bp' % (h, r[h]['sequences'], r[h]['total']))
        json.dump(r, open(d + '/final.json', 'w'), indent=1)

    # 7 ---- BUSCO
    def busco(self, asm):
        if self.c['skip_busco']:
            return say('skipped')
        d = self.d('07_busco')
        fa = (self.p('02_hifiasm', self.pre + '.primary.fasta') if asm not in self.asms else
              self.p('03_screen', '%s.%s.clean.fasta' % (self.pre, asm)))
        sh('cd %s && busco -f -i %s -m genome -l %s -c %d -o %s.%s --out_path . '
           '--download_path %s --offline --opt-out-run-stats'
           % (q(d), q(fa), q(lineage_dir()), self.t, q(self.pre), asm, q(res('busco_downloads'))), 'busco')

    # 8 ---- report
    def report(self):
        from report import make
        from methods import section
        extra = section(self, json.load(open(self.p('01_reads', 'reads.json'))),
                        json.load(open(self.p('02_hifiasm', 'assembly.json'))), LINEAGE, ORGANELLES.split(','),
                        RES, HOME, make_parser()[1], version_of,
                        None if self.c['skip_organelle'] else
                        json.load(open(self.p('05_organelle', 'organelle.json')))['info'], OATKDB)
        make(self, LINEAGE, ref_table(), json.load(open(os.path.join(HOME, 'data', 'EL10.2.busco.json'))), extra)

    def do(self, step):
        name, _, arg = step.partition('.')
        getattr(self, name)(*([arg] if arg else []))


def marker(out, step):
    return os.path.join(out, '.done', step)


def run_step(out, step):
    r = Run(out)
    if step not in r.steps:
        die('%s is not a step of a run with --genome-type %s' % (step, r.type))
    for dep in r.steps[step][0]:
        if not os.path.exists(marker(r.out, dep)):
            die('%s needs %s, which has not finished' % (step, dep))
    say('start ' + step)
    say('version: beetasm ' + VERSION)
    kind = step.split('.')[0]
    for t in STEP_TOOLS[kind] if kind != 'reads' or r.c['bams'] else []:
        say('version: %s %s' % (t, version_of(t)))
    t = time.time()
    r.do(step)
    os.makedirs(r.p('.done'), exist_ok=True)
    open(marker(r.out, step), 'w').write(time.strftime('%F %T\n'))
    say('done %s in %.1f min' % (step, (time.time() - t) / 60))


def downstream(name, steps=STEPS):
    """steps matching name (e.g. 'screen' or 'screen.hap1') and everything that depends on them"""
    s = {k for k in steps if k == name or k.split('.')[0] == name}
    if not s:
        die('unknown step: %s (choose from %s)' % (name, ' '.join(steps)))
    for k, v in steps.items():
        if set(v[0]) & s:
            s.add(k)
    return s


def active_jobs(out):
    f = os.path.join(out, 'jobs.json')
    if not os.path.exists(f) or not shutil.which('squeue'):
        return {}
    jobs = json.load(open(f))
    r = subprocess.run(['squeue', '-h', '-u', str(os.getuid()), '-o', '%i %T'], stdout=subprocess.PIPE,
                       universal_newlines=True)
    if r.returncode:
        die('squeue failed; cannot tell whether earlier jobs are still running')
    live = dict(l.split()[:2] for l in r.stdout.splitlines() if l.strip())
    return {s: (j, live[j]) for s, j in jobs.items() if j in live}


def purge_level(genome_type, level):
    """hifiasm -l: 0 for an inbred, 3 by default for a heterozygous genome"""
    if genome_type == 'inbred':
        if level:
            die('--purge-level is for heterozygous genomes; an inbred is always assembled with -l0')
        return 0
    return level or 3


def cmd_run(a):
    STEPS = steps_of(a.genome_type)
    out = os.path.abspath(a.out)
    bams, fastqs = [os.path.realpath(b) for b in a.bam], [os.path.realpath(f) for f in a.fastq]
    if not bams and not fastqs:
        die('give the reads with --bam or --fastq')
    for kind, files in (('bam', bams), ('fastq', fastqs)):
        for f in files:
            check_input(f, kind)
    if len(set(bams + fastqs)) < len(bams + fastqs):
        die('the same reads file is listed twice')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', a.prefix):
        die('--prefix may contain only letters, digits, _ . -')
    size(a.genome_size), size(a.max_removed)
    if a.min_contig < 0:
        die('--min-contig cannot be negative')
    new = dict(genome_type=a.genome_type, prefix=a.prefix, bams=[[b, os.path.getsize(b)] for b in bams],
               fastqs=[[f, os.path.getsize(f)] for f in fastqs], min_rq=a.min_rq,
               genome_size=a.genome_size, hom_cov=a.hom_cov, purge_level=purge_level(a.genome_type, a.purge_level),
               similarity=a.similarity, hifiasm_args=a.hifiasm_args, organelle_cov=a.organelle_cov,
               foreign_frac=a.foreign_frac, max_ref_cov=a.max_ref_cov, max_removed=a.max_removed,
               drop_review=a.drop_review, min_contig=a.min_contig, mm2_params=a.mm2_params, skip_busco=a.skip_busco,
               scaffold_on='nuclear chromosomes', oatk_cov=a.oatk_cov, skip_organelle=a.skip_organelle)
    live = active_jobs(out)
    if live:
        die('jobs from this run are still queued or running: %s' %
            ' '.join('%s=%s' % (s, j[0]) for s, j in live.items()))
    redo = set().union(*(downstream(s, STEPS) for s in a.redo)) if a.redo else set()
    cf, created, layout = os.path.join(out, 'config.json'), VERSION, LAYOUT
    if os.path.exists(cf):
        saved = json.load(open(cf))
        old, created, layout = saved['settings'], saved['version'], saved.get('layout', 1)
        for k, v in OLD_SETTINGS.items():
            old.setdefault(k, v)
        if old['genome_type'] != a.genome_type:
            die('this run was started with --genome-type %s; use a new --out directory for %s'
                % (old['genome_type'], a.genome_type))
        for k in new:
            if old.get(k) != new[k]:
                need = downstream(AFFECTS[k], STEPS)
                done = {s for s in need if os.path.exists(marker(out, s))}
                if done - redo:
                    die('%s changed (%s -> %s), but finished steps used the old value.\n'
                        'Add --redo %s, or use a new --out directory.'
                        % (k, old.get(k), new[k], AFFECTS[k]))
    elif os.path.isdir(out) and os.listdir(out):
        die('%s is not empty and is not a beetasm run' % out)
    if not a.dry_run:
        bad = resource_problems()
        for kind, names in TOOLS.items():
            if moved(kind):
                bad.append('envs/%s was installed in %s; delete it and run install.sh' % (kind, moved(kind)))
            bad += ['tool not found: ' + t for t in names if not shutil.which(t, path=tool_env(kind)['PATH'])]
        if bad:
            die('not ready to run (see "beetasm check"):\n  ' + '\n  '.join(bad))
        make_chr_fasta()
    result = os.path.join(out, folder('08_report', layout), 'report.md')
    todo = [s for s in STEPS if s in redo or not os.path.exists(marker(out, s))]
    # a step must be repeated if something before it is
    for s in STEPS:
        if set(STEPS[s][0]) & set(todo) and s not in todo:
            todo.append(s)
    todo = [s for s in STEPS if s in todo]
    if not todo:
        return say('everything is finished: ' + result)
    if a.dry_run:
        print('would run: ' + ' '.join(todo))
        return
    os.makedirs(os.path.join(out, 'logs'), exist_ok=True)
    for s in todo:
        if os.path.exists(marker(out, s)):
            os.remove(marker(out, s))
    cfg = dict(new, bams=bams, fastqs=fastqs, threads=a.threads, settings=new, version=created, layout=layout)
    json.dump(cfg, open(cf + '.part', 'w'), indent=1)
    os.rename(cf + '.part', cf)
    me = [sys.executable, os.path.join(HOME, 'beetasm.py'), 'step', '-o', out]
    if not a.slurm:
        for s in todo:
            log = os.path.join(out, 'logs', s + '.log')
            say('%s (log: %s)' % (s, log))
            with open(log, 'w') as f:
                r = subprocess.run(me + [s], stdout=f, stderr=subprocess.STDOUT)
            if r.returncode:
                sys.stderr.write(''.join(open(log).readlines()[-15:]))
                die('%s failed; fix the cause and run the same command again to resume' % s)
        return say('finished: ' + result)
    jobs = {}
    for s in todo:
        deps, cpu, mem, tm = STEPS[s]
        if s == 'assemble':
            mem, tm = a.asm_mem, a.asm_time
        cmd = ['sbatch', '--parsable', '-J', 'beetasm_%s_%s' % (a.prefix, s), '-c', str(min(cpu, a.threads)),
               '--mem', mem, '-t', tm, '-o', os.path.join(out, 'logs', s + '.log'), '-N', '1', '-n', '1']
        need = [jobs[x] for x in deps if x in jobs]
        if need:
            cmd += ['-d', 'afterok:' + ':'.join(need), '--kill-on-invalid-dep=yes']
        if a.mail:
            cmd += ['--mail-user', a.mail, '--mail-type', 'END,FAIL' if s == 'report' else 'FAIL']
        cmd += shlex.split(a.sbatch_args) + ['--wrap', ' '.join(map(q, me + [s]))]
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if r.returncode:
            if jobs:
                subprocess.run(['scancel'] + list(jobs.values()))
            die('sbatch failed for %s; jobs already submitted were cancelled:\n%s' % (s, r.stderr))
        jobs[s] = r.stdout.strip().split(';')[0]
        json.dump(jobs, open(os.path.join(out, 'jobs.json'), 'w'), indent=1)
        print('%-14s job %s' % (s, jobs[s]))
    say('submitted; follow with: beetasm status -o ' + out)


def cmd_status(a):
    out = os.path.abspath(a.out)
    if not os.path.exists(os.path.join(out, 'config.json')):
        die('not a beetasm run: ' + out)
    live = active_jobs(out)
    for s in Run(out).steps:
        m, log = marker(out, s), os.path.join(out, 'logs', s + '.log')
        if s in live:
            st = '%s (job %s)' % (live[s][1].lower(), live[s][0])
        elif os.path.exists(m):
            st = 'done      ' + open(m).read().strip()
        elif os.path.exists(log):
            st = 'not finished; see ' + log
        else:
            st = 'not started'
        print('%-14s %s' % (s, st))


def make_parser():
    ap = argparse.ArgumentParser(prog='beetasm', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--version', action='version', version=VERSION)
    sp = ap.add_subparsers(dest='cmd', required=True)
    s = sp.add_parser('setup', help='fill the resource directory (copies local files or downloads)')
    s.add_argument('--ref', help='local EL10.2 FASTA (NCBI accessions or chr1.. names)')
    s.add_argument('--organelles', help='local FASTA with the five organelle genomes')
    s.add_argument('--kraken', help='local Kraken2 PlusPFP database directory')
    s.add_argument('--oatkdb', help='local OatkDB directory with the embryophyta files')
    s.add_argument('--busco', help='local %s directory' % LINEAGE)
    sp.add_parser('check', help='check tools and resources')
    F = argparse.ArgumentDefaultsHelpFormatter
    r = sp.add_parser('run', help='run or resume the pipeline', formatter_class=F)
    r.add_argument('-b', '--bam', nargs='+', default=[], help='HiFi BAM file(s)')
    r.add_argument('-q', '--fastq', nargs='+', default=[], help='HiFi FASTQ file(s), plain or gzip-compressed. Give '
                   '--bam, --fastq or both; all reads must come from ONE genotype')
    r.add_argument('-p', '--prefix', required=True, help='sample name used in file names')
    r.add_argument('-o', '--out', required=True, help='output directory')
    r.add_argument('-g', '--genome-type', default='heterozygous', choices=('heterozygous', 'inbred'),
                   type=lambda x: 'inbred' if x == 'homozygous' else x,
                   help='heterozygous: two phased haplotypes (hifiasm -l3); '
                        'inbred ("homozygous" also works): one assembly (hifiasm -l0)')
    r.add_argument('-t', '--threads', type=int, default=24, help='maximum threads per step')
    r.add_argument('--redo', nargs='+', default=[], metavar='STEP', help='repeat these steps and all later ones')
    r.add_argument('--dry-run', action='store_true', help='only list the steps that would run')
    r.add_argument('--skip-organelle', action='store_true', help='leave out pt and mt')
    r.add_argument('--skip-busco', action='store_true', help='leave out BUSCO')
    g = r.add_argument_group('SLURM')
    g.add_argument('--slurm', action='store_true', help='submit each step as a linked job')
    g.add_argument('--asm-mem', default=STEPS['assemble'][2], help='memory of the hifiasm job')
    g.add_argument('--asm-time', default=STEPS['assemble'][3], help='time limit of the hifiasm job')
    g.add_argument('--mail', default='', help='e-mail on failure and at the end')
    g.add_argument('--sbatch-args', default='', help='extra sbatch options, e.g. "--partition=x"')
    g = r.add_argument_group('assembly')
    g.add_argument('--min-rq', type=float, default=.99, help='minimum read accuracy (rq tag); BAM only')
    g.add_argument('--genome-size', default='700m', help='haploid genome size, used to find the homozygous peak')
    g.add_argument('--hom-cov', type=int, default=0, help='homozygous coverage; 0 = detect')
    g.add_argument('--purge-level', type=int, choices=(1, 2, 3), help='hifiasm -l for a heterozygous genome; not set = 3')
    g.add_argument('--similarity', type=float, default=0, help='hifiasm -s; 0 = hifiasm default')
    g.add_argument('--hifiasm-args', default='', help='other hifiasm options, quoted')
    g = r.add_argument_group('screen')
    g.add_argument('--organelle-cov', type=float, default=.8, help='organelle: minimum fraction of contig matched')
    g.add_argument('--foreign-frac', type=float, default=.03, help='contaminant: minimum fraction of foreign k-mers')
    g.add_argument('--max-ref-cov', type=float, default=.1, help='contaminant: maximum fraction aligned to EL10.2')
    g.add_argument('--drop-review', action='store_true', help='also remove contigs called "review"')
    g.add_argument('--min-contig', type=int, default=10000,
                   help='keep only nuclear contigs longer than this (bp); 0 = keep all')
    g.add_argument('--max-removed', default='40m', help='stop if more than this is removed from an assembly as '
                   'organelle, contaminant or review')
    g = r.add_argument_group('scaffolding')
    g.add_argument('--mm2-params', default='-x asm10', help='minimap2 options for RagTag')
    g = r.add_argument_group('organelles')
    g.add_argument('--oatk-cov', type=int, default=0, help='Oatk coverage cutoff; 0 = 6 times the nuclear '
                   'coverage, then 4 and 9 times if a genome is not one complete circle')
    s = sp.add_parser('status', help='show the progress of a run')
    s.add_argument('-o', '--out', required=True)
    s = sp.add_parser('step', help='run one step (used by the pipeline)')
    s.add_argument('-o', '--out', required=True)
    s.add_argument('step', choices=list(STEPS) + [s for s in INBRED_STEPS if s not in STEPS])
    return ap, r


def main():
    a = make_parser()[0].parse_args()
    if a.cmd == 'step':
        return run_step(a.out, a.step)
    dict(setup=cmd_setup, check=cmd_check, run=cmd_run, status=cmd_status)[a.cmd](a)


if __name__ == '__main__':
    main()
