#ifndef lint
static const char RCSid[] = "$Id$";
#endif
/*
 * Accumulate ray contributions for a set of materials
 * Controlling process for multiple children
 */

#include <signal.h>
#include "random.h"
#include "rcontrib.h"
#include "selcall.h"

#if defined(_WIN32) || defined(_WIN64)
#define MAXIQ 65536
#else
#define	MAXIQ		(int)(PIPE_BUF/(sizeof(FVECT)*2))
#endif

/* Modifier contribution queue (results waiting to be output) */
typedef struct s_binq {
	RNUMBER		ndx;		/* index for this entry */
	RNUMBER		nadded;		/* accumulated so far */
	struct s_binq	*next;		/* next in queue */
	MODCONT		*mca[1];	/* contrib. array (extends struct) */
} BINQ;

static BINQ	*out_bq = NULL;		/* output bin queue */
static BINQ	*free_bq = NULL;	/* free queue entries */

#if defined(_WIN32) || defined(_WIN64)
static HANDLE kid_h[MAXPROCESS]; /* win32 handles for child output */
#endif
static SUBPROC	kidpr[MAXPROCESS];	/* our child processes */

static struct {
	RNUMBER	r1;			/* assigned ray starting index */
	FILE	*infp;			/* file pointer to read from process */
	int	nr;			/* number of rays to sum (0 if free) */
} kida[MAXPROCESS];		/* our child process i/o */


/* Get new bin queue entry */
static BINQ *
new_binq()
{
	BINQ	*bp;
	int	i;

	if (free_bq != NULL) {		/* something already available? */
		bp = free_bq;
		free_bq = bp->next;
		bp->next = NULL;
		bp->nadded = 0;
		return(bp);
	}
					/* else allocate fresh */
	bp = (BINQ *)malloc(sizeof(BINQ) + sizeof(MODCONT *)*(nmods-1));
	if (bp == NULL)
		goto memerr;
	for (i = nmods; i--; ) {
		MODCONT	*mp = (MODCONT *)lu_find(&modconttab,modname[i])->data;
		bp->mca[i] = (MODCONT *)malloc(mcsize(mp->nbins));
		if (bp->mca[i] == NULL)
			goto memerr;
		memcpy(bp->mca[i], mp, sizeof(MODCONT)-sizeof(DCOLORV));
		/* memset(bp->mca[i]->cbin, 0, DCOLORSIZ*mp->nbins); */
	}
	bp->ndx = 0;
	bp->nadded = 0;
	bp->next = NULL;
	return(bp);
memerr:
	error(SYSTEM, "out of memory in new_binq()");
	return(NULL);
}


/* Free a bin queue entry */
static void
free_binq(BINQ *bp)
{
	int	i;

	if (bp == NULL) {		/* signal to release our free list */
		while ((bp = free_bq) != NULL) {
			free_bq = bp->next;
			for (i = nmods; i--; )
				free(bp->mca[i]);
				/* Note: we don't own bp->mca[i]->binv */
			free(bp);
		}
		return;
	}
					/* clear sums for next use */
/*	for (i = nmods; i--; )
		memset(bp->mca[i]->cbin, 0, DCOLORSIZ*bp->mca[i]->nbins);
*/
	if (bp->next != NULL)
		error(CONSISTENCY, "free_binq() handed list");
	bp->ndx = 0;
	bp->next = free_bq;		/* push onto free list */
	free_bq = bp;
}


/* Add modifier values to accumulation record in queue and clear */
static void
queue_modifiers()
{
	MODCONT	*mpin, *mpout;
	DCOLORV	*ssrc, *sdst;
	int	i;

	if ((accumulate > 0) | (out_bq == NULL))
		error(CONSISTENCY, "bad call to queue_modifiers()");

	for (i = nmods; i--; ) {
		mpin = (MODCONT *)lu_find(&modconttab,modname[i])->data;
		mpout = out_bq->mca[i];
		ssrc = mcbin(mpin, mpin->nbins);
		sdst = mcbin(mpout, mpout->nbins);
		while (sdst > mpout->cbin)
			*--sdst += *--ssrc;
		memset(mpin->cbin, 0, DCOLORSIZ*mpin->nbins);
	}
	out_bq->nadded++;
}


/* Sum one modifier record into another (updates nadded) */
static void
add_modbin(BINQ *dst, BINQ *src)
{
	MODCONT	*mpin, *mpout;
	DCOLORV	*ssrc, *sdst;
	int	i;

	for (i = nmods; i--; ) {
		mpin = src->mca[i];
		mpout = dst->mca[i];
		ssrc = mcbin(mpin, mpin->nbins);
		sdst = mcbin(mpout, mpout->nbins);
		while (sdst > mpout->cbin)
			*--sdst += *--ssrc;
	}
	dst->nadded += src->nadded;
}


/* Queue values for later output */
static void
queue_output(BINQ *bp)
{
	BINQ	*b_last, *b_cur;

	if (accumulate <= 0) {		/* just accumulating? */
		if (out_bq == NULL) {
			bp->next = NULL;
			out_bq = bp;
		} else {
			add_modbin(out_bq, bp);
			free_binq(bp);
		}
		return;
	}
	b_last = NULL;			/* insert in output queue */
	for (b_cur = out_bq; b_cur != NULL && b_cur->ndx < bp->ndx;
				b_cur = b_cur->next)
		b_last = b_cur;

	if (b_last != NULL) {
		bp->next = b_cur;
		b_last->next = bp;
	} else {
		bp->next = out_bq;
		out_bq = bp;
	}
	if (accumulate == 1)		/* no accumulation? */
		return;
	b_cur = out_bq;			/* else merge accumulation entries */
	while (b_cur->next != NULL) {
		if (b_cur->nadded >= accumulate ||
				(b_cur->ndx-1)/accumulate !=
				(b_cur->next->ndx-1)/accumulate) {
			b_cur = b_cur->next;
			continue;
		}
		add_modbin(b_cur, b_cur->next);
		b_last = b_cur->next;
		b_cur->next = b_last->next;
		b_last->next = NULL;
		free_binq(b_last);
	}
}


/* Count number of records ready for output */
static int
queue_ready()
{
	int	nready = 0;
	BINQ	*bp;

	for (bp = out_bq; bp != NULL && bp->nadded >= accumulate &&
				bp->ndx == lastdone+nready*accumulate+1;
				bp = bp->next)
		++nready;

	return(nready);
}


/* Catch up with output queue by producing ready results */
static int
output_catchup(int nmax)
{
	int	nout = 0;
	BINQ	*bp;
	int	i;
					/* output ready results */
	while (out_bq != NULL && out_bq->nadded >= accumulate
				&& out_bq->ndx == lastdone+1) {
		if ((nmax > 0) & (nout >= nmax))
			break;
		bp = out_bq;			/* pop off first entry */
		out_bq = bp->next;
		bp->next = NULL;
		for (i = 0; i < nmods; i++)	/* output record */
			mod_output(bp->mca[i]);
		end_record();
		free_binq(bp);			/* free this entry */
		lastdone += accumulate;
		++nout;
	}
	return(nout);
}


/* Put a zero record in results queue & output */
void
put_zero_record(int ndx)
{
	BINQ	*bp = new_binq();
	int	i;

	for (i = nmods; i--; )
		memset(bp->mca[i]->cbin, 0, DCOLORSIZ*bp->mca[i]->nbins);
	bp->ndx = ndx;
	bp->nadded = 1;
	queue_output(bp);
	output_catchup(0);
}


/* Get results from child process and add to queue */
static void
queue_results(int k)
{
	BINQ	*bq = new_binq();	/* get results holder */
	int	j;

	bq->ndx = kida[k].r1;
	bq->nadded = kida[k].nr;
					/* read from child */
	for (j = 0; j < nmods; j++)
		if (getbinary(bq->mca[j]->cbin, DCOLORSIZ, bq->mca[j]->nbins,
					kida[k].infp) != bq->mca[j]->nbins)
			error(SYSTEM, "read error from render process");
			
	queue_output(bq);		/* put results in output queue */
	kida[k].nr = 0;			/* mark child as available */
}

#if defined(_WIN32) || defined(_WIN64)

static void
reseed_worker(int wid)
{
	unsigned long seed;
	seed = (unsigned long)getpid() ^ (unsigned long)(wid+1)*0x9e3779b9u;
	if (rand_samp)
		seed ^= (unsigned long)time(0);
	srandom(seed);
	initurand(rand_samp ? 0 : 2048);
}

static char **
worker_argv(int wid, char **idstrp)
{
	char idbuf[32];
	char **av;
	int i,j;

	snprintf(idbuf, sizeof(idbuf), "%d:%llu", wid,
			(unsigned long long)(UINT_PTR)rc_result_ready);
	*idstrp = strdup(idbuf);
	if (*idstrp == NULL)
		error(SYSTEM, "out of memory in worker_argv()");

	/*
	 * Insert worker flag right after argv[0] so we don't accidentally break option arguments 
	 */
	av = (char **)calloc(gargc + 3, sizeof(char *));
	if (av == NULL)
		error(SYSTEM, "out of memory in worker_argv()");

	j = 0;
	av[j++] = gargv[0];
	av[j++] = "-W";
	av[j++] = *idstrp;
	for (i = 1; i < gargc; i++)
		av[j++] = gargv[i];
	av[j] = NULL;
	return(av);
}

#endif /* _WIN32 || _WIN64 */

/* callback to set output spec to NULL (stdout) */
static int
set_stdout(const LUENT *le, void *p)
{
	(*(MODCONT *)le->data).outspec = NULL;
	return(0);
}


static void
connect_child(int rval)
{
	if (rval != PIPE_BUF)
		error(CONSISTENCY, "bad value from open_process()");
				/* connect to child's output */
	kida[nchild].infp = fdopen(kidpr[nchild].r, "rb");
	if (kida[nchild].infp == NULL)
		error(SYSTEM, "out of memory in in_rchild()");
#if defined(_WIN32) || defined(_WIN64)
	kid_h[nchild] = (HANDLE)_get_osfhandle(kidpr[nchild].r);
	if (kid_h[nchild] == INVALID_HANDLE_VALUE)
		error(SYSTEM, "bad child pipe handle");
#endif
	kida[nchild++].nr = 0;	/* mark as available */
}

#if defined(_WIN32) || defined(_WIN64)
/* The scheduler signals when its one-worker direct pass has exited.
 * Only an ordinary, fixed-size daylight run can borrow that worker. */
static HANDLE daylight_slot;

static void
start_win_worker(void)
{
	char *idstr = NULL;
	char **av = worker_argv(nchild, &idstr);
	int rval = open_process(&kidpr[nchild], av);
	free(idstr);
	free(av);
	if (rval <= 0)
		error(SYSTEM, "open_process() call failed");
	connect_child(rval);
}

static void
check_daylight_slot(void)
{
	DWORD state = WaitForSingleObject(daylight_slot, 0);
	if (state == WAIT_TIMEOUT)
		return;
	CloseHandle(daylight_slot);
	daylight_slot = NULL;
	if (state != WAIT_OBJECT_0 || raysleft < (RNUMBER)nchild*accumulate)
		return;
	start_win_worker();
	fprintf(stderr, "rcontrib: direct daylight finished, now using %d workers\n",
			nchild);
}
#endif

/* Start child processes if we can (call only once in parent!) */
int
in_rchild()
{
	int	rval;

#if defined(_WIN32) || defined(_WIN64)
	if (rc_worker) {				/* spawned worker process */
		nchild = -1;
		nproc = 1;
		SET_FILE_BINARY(stdin);
		SET_FILE_BINARY(stdout);
		lu_doall(&modconttab, &set_stdout, NULL);
		lu_done(&ofiletab);
		inpfmt = (sizeof(RREAL)==sizeof(double)) ? 'd' : 'f';
		outfmt = 'd';
		header = 0;
		yres = 0;
		raysleft = 0;
		if (accumulate == 1) {
			waitflush = xres = 1;
			account = accumulate = 1;
		} else {
			waitflush = xres = 0;
			account = accumulate = 0;
		}
		reseed_worker(rc_worker_id);
		return(1);
	}
	/* One ordinary single-column record fits in one assignment. Do not
	 * start more workers than records. Keep the parent/worker protocol
	 * even when the single requested record uses just one worker. */
	int workers = nproc;
	if (xres <= 1 && yres > 0 && yres < workers &&
			accumulate > 0 && accumulate < MAXIQ && !rc_adaptive_accumulate)
		workers = yres;
	{
		SECURITY_ATTRIBUTES sa = {sizeof(sa), NULL, TRUE};
		rc_result_ready = CreateEventA(&sa, FALSE, FALSE, NULL);
		if (!rc_result_ready)
			error(SYSTEM, "cannot create render result event");
	}
	if (workers < MAXPROCESS && xres <= 1 && yres > workers &&
			accumulate > 1 && accumulate < MAXIQ && !rc_adaptive_accumulate) {
		const char *slot = getenv("EIGCM_DAYLIGHT_SLOT");
		if (slot && *slot)
			daylight_slot = OpenEventA(SYNCHRONIZE, FALSE, slot);
	}
	while (nchild < workers)
		start_win_worker();
#else
	while (nchild < nproc) {	/* fork until target reached */
		errno = 0;
		rval = open_process(&kidpr[nchild], NULL);
		if (rval < 0)
			error(SYSTEM, "open_process() call failed");
		if (rval == 0) {	/* if in child, set up & return true */
			lu_doall(&modconttab, &set_stdout, NULL);
			lu_done(&ofiletab);
			while (nchild--) {	/* don't share other pipes */
				close(kidpr[nchild].w);
				fclose(kida[nchild].infp);
			}
			inpfmt = (sizeof(RREAL)==sizeof(double)) ? 'd' : 'f';
			outfmt = 'd';
			header = 0;
			yres = 0;
			raysleft = 0;
			if (accumulate == 1) {
				waitflush = xres = 1;
				account = accumulate = 1;
			} else {	/* parent controls accumulation */
				waitflush = xres = 0;
				account = accumulate = 0;
			}
			return(1);	/* return "true" in child */
		}
		connect_child(rval);
	}
#endif
#ifdef getc_unlocked
	for (rval = nchild; rval--; )	/* avoid mutex overhead */
		flockfile(kida[rval].infp);
#endif
	return(0);			/* return "false" in parent */
}


/* Close child processes */
void
end_children(int immed)
{
	int	i;

#ifdef SIGKILL				/* error mode -- quick exit */
	for (i = nchild*immed; i-- > 0; )
		kill(kidpr[nchild].pid, SIGKILL);
#endif
	for (i = nchild; i-- > 0; ) {
		if (kida[i].infp != NULL) {
			fclose(kida[i].infp);
			kida[i].infp = NULL;
		}
		kidpr[i].r = -1;
	}
	if ((i = close_processes(kidpr, nchild)) > 0 && !immed) {
		sprintf(errmsg, "rendering process returned bad status (%d)",
					i);
			error(WARNING, errmsg);
	}
#if defined(_WIN32) || defined(_WIN64)
	if (daylight_slot) {
		CloseHandle(daylight_slot);
		daylight_slot = NULL;
	}
	if (rc_result_ready) {
		CloseHandle(rc_result_ready);
		rc_result_ready = NULL;
	}
#endif
}


/* Wait for the next available child, managing output queue simultaneously */
#if defined(_WIN32) || defined(_WIN64)
static int
next_child_nq(int flushing)
{
	int	i;
	int	anybusy;
	int	nqr;
	int	firstfree;

	for (;;) {
		if (!flushing) {
			if (daylight_slot)
				check_daylight_slot();
			for (i = nchild; i--;) {
				if (!kida[i].nr)
					return(i);
			}
		}
		/* -c 0 must retain its sole sum until every worker is drained. */
		nqr = accumulate > 0 ? queue_ready() : 0;
		if (nqr > 0) {
			if (!flushing && nqr > nchild) {
				output_catchup(nqr - nchild);
			} else {
				output_catchup(0);
			}
		}

		anybusy = 0;
		firstfree = -1;
		{
			DWORD	avail;
			/*
			 * Drain all workers with pending output so we don't serialize execution on pipe backpressure.
			 */
			for (i = nchild; i--; ) {
				if (!kida[i].nr)
					continue;
				anybusy = 1;
				avail = 0;
				if (!PeekNamedPipe(kid_h[i], NULL, 0, NULL, &avail, NULL)) {
					error(SYSTEM, "render worker exited before returning its record");
				}
				/* A record can exceed the pipe buffer. Drain the stream
				 * as soon as the worker has begun writing its record. */
				if (avail > 0) {
					queue_results(i);
					if (firstfree < 0)
						firstfree = i;
				}
			}
		}
		if (!flushing && firstfree >= 0)
			return(firstfree);
		if (!anybusy)			/* nothing to wait for */
			return(-1);
		/* A hint wakes the controller, then all busy pipes are checked.
		 * The timeout also handles oversized writes and worker failures. */
		if (WaitForSingleObject(rc_result_ready, 20) == WAIT_FAILED)
			error(SYSTEM, "render result wait failed");
	}
}
#else
static int
next_child_nq(int flushing)
{
	static struct timeval	polling;
	struct timeval		*pmode;
	fd_set			readset, errset;
	int			i, n, nr, nqr;

	if (!flushing)			/* see if there's one free */
		for (i = nchild; i--; )
			if (!kida[i].nr)
				return(i);

	nqr = queue_ready();		/* choose blocking mode or polling */
	if ((nqr > 0) & !flushing)
		pmode = &polling;
	else
		pmode = NULL;
tryagain:				/* catch up with output? */
	if (pmode == &polling) {
		if (nqr > nchild)	/* don't get too far behind */
			nqr -= output_catchup(nqr-nchild);
	} else if (nqr > 0)		/* clear output before blocking */
		nqr -= output_catchup(0);
					/* prepare select() call */
	FD_ZERO(&readset); FD_ZERO(&errset);
	n = nr = 0;
	for (i = nchild; i--; ) {
		if (kida[i].nr) {
			FD_SET(kidpr[i].r, &readset);
			++nr;
		}
		FD_SET(kidpr[i].r, &errset);
		if (kidpr[i].r >= n)
			n = kidpr[i].r + 1;
	}
	if (!nr)			/* nothing to wait for? */
		return(-1);
	if ((nr > 1) | (pmode == &polling)) {
		errno = 0;
		nr = select(n, &readset, NULL, &errset, pmode);
		if (!nr) {
			pmode = NULL;	/* try again, blocking this time */
			goto tryagain;
		}
		if (nr < 0)
			error(SYSTEM, "select() error in next_child_nq()");
	} else
		FD_ZERO(&errset);
	n = -1;				/* read results from child(ren) */
	for (i = nchild; i--; ) {
		if (FD_ISSET(kidpr[i].r, &errset))
			error(USER, "rendering process died");
		if (FD_ISSET(kidpr[i].r, &readset))
			queue_results(n = i);
	}
	return(n);			/* first available child */
}
#endif


/* Number of scalar contribution values in one accumulation record. */
static size_t
adaptive_value_count(void)
{
	size_t	nvalues = 0;
	int	i;

	for (i = 0; i < nmods; i++) {
		MODCONT *mp = (MODCONT *)lu_find(&modconttab, modname[i])->data;
		nvalues += (size_t)mp->nbins * NCSAMP;
	}
	return(nvalues);
}


/* Locate a pending accumulation record by its first ray index. */
static BINQ *
adaptive_find_record(RNUMBER first_ray)
{
	BINQ	*bp;

	for (bp = out_bq; bp != NULL && bp->ndx <= first_ray; bp = bp->next)
		if (bp->ndx == first_ray)
			return(bp);
	return(NULL);
}


/* Compare one record's cumulative mean with its preceding checkpoint. */
static int
adaptive_record_converged(BINQ *bp, int nsamples, double *previous,
		int *have_previous, int *stable_count)
{
	double	sum_delta2 = 0., sum_current2 = 0.;
	double	max_delta = 0., max_current = 0.;
	size_t	nvalues = 0;
	int	i, j;

	if (bp == NULL || bp->nadded != nsamples)
		error(CONSISTENCY, "adaptive accumulation queue mismatch");
	for (i = 0; i < nmods; i++) {
		MODCONT *mp = bp->mca[i];
		const size_t count = (size_t)mp->nbins * NCSAMP;

		for (j = 0; j < (int)count; j++, nvalues++) {
			double current = mp->cbin[j] / (double)nsamples;
			if (*have_previous) {
				double delta = current - previous[nvalues];
				double adelta = fabs(delta);
				double acurrent = fabs(current);
				sum_delta2 += delta*delta;
				sum_current2 += current*current;
				if (adelta > max_delta) max_delta = adelta;
				if (acurrent > max_current) max_current = acurrent;
			}
			previous[nvalues] = current;
		}
	}
	if (!*have_previous) {
		*have_previous = 1;
		return(0);
	}
	if (nsamples < rc_adaptive_minimum ||
			(max_current <= rc_adaptive_absolute_floor &&
			nsamples < rc_adaptive_zero_minimum)) {
		*stable_count = 0;
		return(0);
	}
	{
		double floor2 = rc_adaptive_absolute_floor *
				rc_adaptive_absolute_floor * (double)nvalues;
		double rms_relative = sqrt(sum_delta2 /
				(sum_current2 > floor2 ? sum_current2 : floor2));
		double peak_relative = max_delta /
				(max_current > rc_adaptive_absolute_floor ?
				max_current : rc_adaptive_absolute_floor);

		if (rms_relative <= rc_adaptive_rms_tolerance &&
				peak_relative <= rc_adaptive_peak_tolerance)
			++*stable_count;
		else
			*stable_count = 0;
	}
	return(*stable_count >= rc_adaptive_stable_rounds);
}


/* Scale a partial sum so regular -c normalization yields its true mean. */
static void
adaptive_mark_partial(BINQ *bp, int nsamples)
{
	double	scale = (double)accumulate / (double)nsamples;
	int	i, j;

	if (bp == NULL || bp->nadded != nsamples)
		error(CONSISTENCY, "bad partial adaptive accumulation record");
	for (i = 0; i < nmods; i++) {
		MODCONT *mp = bp->mca[i];
		for (j = mp->nbins*NCSAMP; j--; )
			mp->cbin[j] *= scale;
	}
	bp->nadded = accumulate;
}


/* Read a complete block so its records can advance in parallel. */
static void
adaptive_read_block(FVECT *rays, int nrecords)
{
	const int	nrays = nrecords*accumulate;
	int	i;

	for (i = 0; i < nrays; i++) {
		if (getvec(rays[2*i]) < 0 || getvec(rays[2*i+1]) < 0)
			error(USER, "unexpected EOF in adaptive accumulation block");
		++lastray;
		(void)morays();
	}
}


/* Trace one checkpoint for every active record in a buffered block. */
static void
adaptive_trace_block_stage(const FVECT *rays, RNUMBER first_ray,
		int nrecords, const unsigned char *active,
		int sample_start, int sample_count)
{
	const int	qlimit = MAXIQ-1;
	FVECT		*orgdir = (FVECT *)malloc(sizeof(FVECT)*2*MAXIQ);
	int		r;

	if (orgdir == NULL)
		error(SYSTEM, "out of memory in adaptive_trace_block_stage");
	for (r = 0; r < nrecords; r++) {
		int	offset = 0;

		if (!active[r])
			continue;
		while (offset < sample_count) {
			int ninq = sample_count-offset < qlimit ?
					sample_count-offset : qlimit;
			int worker = next_child_nq(0);
			int nbytes;
			const FVECT *source = rays + 2*((size_t)r*accumulate +
					sample_start + offset);

			memcpy(orgdir, source, sizeof(FVECT)*2*ninq);
			memset(orgdir[2*ninq], 0, sizeof(FVECT)*2);
			nbytes = (ninq+1)*sizeof(FVECT)*2;
			if (writebuf(kidpr[worker].w, orgdir, nbytes) != nbytes)
				error(SYSTEM, "pipe write error");
			kida[worker].r1 = first_ray + (RNUMBER)r*accumulate +
					sample_start + offset;
			kida[worker].nr = ninq;
			offset += ninq;
		}
	}
	while (next_child_nq(1) >= 0)
		;
	free(orgdir);
}


/* Parent controller using block-wavefront adaptive accumulation. */
static void
adaptive_parental_loop(void)
{
	const size_t	nvalues = adaptive_value_count();
	const int	block_capacity = 4*nproc;
	FVECT		*rays = (FVECT *)malloc(sizeof(FVECT)*2*
			(size_t)block_capacity*accumulate);
	double		*previous = (double *)malloc(sizeof(double)*
			(size_t)block_capacity*nvalues);
	unsigned char	*active = (unsigned char *)malloc(block_capacity);
	int		*have_previous = (int *)malloc(sizeof(int)*block_capacity);
	int		*stable_count = (int *)malloc(sizeof(int)*block_capacity);
	int		*sample_count = (int *)malloc(sizeof(int)*block_capacity);
	FILE		*report = NULL;
	RNUMBER	total_traced = 0, total_possible = 0;
	int		nrecords = 0;

	if (rays == NULL || previous == NULL || active == NULL ||
			have_previous == NULL || stable_count == NULL ||
			sample_count == NULL)
		error(SYSTEM, "out of memory in adaptive_parental_loop");
	if (rc_adaptive_report != NULL) {
		report = fopen(rc_adaptive_report, "w");
		if (report == NULL)
			error(SYSTEM, "cannot open adaptive accumulation report");
		fputs("# record samples maximum\n", report);
	}
#ifdef getc_unlocked
	flockfile(stdin);
#endif
	while (raysleft > 0) {
		RNUMBER	first_ray = lastray + 1;
		RNUMBER	remaining_records = raysleft / accumulate;
		int	nblock = remaining_records < (RNUMBER)block_capacity ?
				(int)remaining_records : block_capacity;
		int	target = rc_adaptive_initial;
		int	sampled = 0, nactive = nblock;
		int	r;

		if (nblock <= 0)
			error(CONSISTENCY, "partial adaptive input record");
		adaptive_read_block(rays, nblock);
		memset(active, 1, nblock);
		memset(have_previous, 0, sizeof(int)*nblock);
		memset(stable_count, 0, sizeof(int)*nblock);
		memset(sample_count, 0, sizeof(int)*nblock);
		if (target > accumulate) target = accumulate;
		while (nactive > 0) {
			adaptive_trace_block_stage(rays, first_ray, nblock, active,
					sampled, target-sampled);
			sampled = target;
			if (sampled >= accumulate) {
				for (r = 0; r < nblock; r++)
					if (active[r]) {
						active[r] = 0;
						sample_count[r] = accumulate;
					}
				nactive = 0;
				output_catchup(0);
				break;
			}
			for (r = 0; r < nblock; r++) {
				BINQ *bp;

				if (!active[r])
					continue;
				bp = adaptive_find_record(first_ray +
						(RNUMBER)r*accumulate);
				if (adaptive_record_converged(bp, sampled,
						previous + (size_t)r*nvalues,
						&have_previous[r], &stable_count[r])) {
					adaptive_mark_partial(bp, sampled);
					active[r] = 0;
					sample_count[r] = sampled;
					--nactive;
				}
			}
			output_catchup(0);
			if (nactive > 0)
				target = target > accumulate/2 ? accumulate : target*2;
		}
		output_catchup(0);
		if (lastdone != lastray)
			error(CONSISTENCY, "adaptive block output mismatch");
		for (r = 0; r < nblock; r++) {
			if (report != NULL)
				fprintf(report, "%d %d %d\n", nrecords+r,
						sample_count[r], accumulate);
			total_traced += sample_count[r];
			total_possible += accumulate;
		}
		nrecords += nblock;
	}
	while (next_child_nq(1) >= 0)
		;
	if (using_stdout)
		fflush(stdout);
	if (out_bq != NULL)
		error(CONSISTENCY, "unfinished adaptive accumulation record");
	if (report != NULL)
		fclose(report);
	fprintf(stderr,
		"%s: adaptive accumulation traced %lu/%lu rays (%.1f%%)\n",
		progname, (unsigned long)total_traced, (unsigned long)total_possible,
		total_possible ? 100.*(double)total_traced/(double)total_possible : 0.);
	free(sample_count);
	free(stable_count);
	free(have_previous);
	free(active);
	free(previous);
	free(rays);
	free_binq(NULL);
	lu_done(&ofiletab);
	if (raysleft)
		error(USER, "unexpected EOF on input");
}


/* Run parental oversight loop */
void
parental_loop()
{
	const int	qlimit = (accumulate == 1) ? 1 :
				(accumulate > 0) & (accumulate < MAXIQ) ?
						accumulate : MAXIQ-1;
	int		ninq = 0;
	int		i, n;

	if (rc_adaptive_accumulate) {
		adaptive_parental_loop();
		return;
	}
					/* load rays from stdin & process */
#if defined(_WIN32) || defined(_WIN64)
	FVECT	*orgdir = (FVECT *)malloc(sizeof(FVECT)*2*(qlimit+1));
	if (orgdir == NULL)
		error(SYSTEM, "out of memory in parental_loop()");
#else
	FVECT	orgdir[2*MAXIQ];
#endif
#ifdef getc_unlocked
	flockfile(stdin);		/* avoid lock/unlock overhead */
#endif
	while (getvec(orgdir[2*ninq]) == 0 && getvec(orgdir[2*ninq+1]) == 0) {
		const int	zero_ray = orgdir[2*ninq+1][0] == 0.0 &&
						(orgdir[2*ninq+1][1] == 0.0) &
						(orgdir[2*ninq+1][2] == 0.0);
		ninq += !zero_ray;
				/* Zero ray cannot go in input queue */
		if (zero_ray ? ninq : ninq >= qlimit ||
			    lastray/accumulate != (lastray+ninq)/accumulate) {
			i = next_child_nq(0);		/* manages output */
			n = ninq;
			if (accumulate > 1)		/* need terminator? */
				memset(orgdir[2*n++], 0, sizeof(FVECT)*2);
			n *= sizeof(FVECT)*2;		/* send assignment */
			if (writebuf(kidpr[i].w, orgdir, n) != n)
				error(SYSTEM, "pipe write error");
			kida[i].r1 = lastray+1;
			lastray += kida[i].nr = ninq;	/* mark as busy */
			if (lastray < lastdone) {	/* RNUMBER wrapped? */
				while (next_child_nq(1) >= 0)
					;
				lastray -= ninq;
				lastdone = lastray %= accumulate;
			}
			ninq = 0;
		}
		if (zero_ray) {				/* put bogus record? */
			if ((yres <= 0) | (xres <= 1) &&
					(lastray+1) % accumulate == 0) {
				while (next_child_nq(1) >= 0)
					;		/* clear the queue */
				lastdone = lastray = accumulate-1;
				waitflush = 1;		/* flush next */
			}
			put_zero_record(++lastray);
		}
		if (!morays())
			break;				/* preemptive EOI */
	}
	while (next_child_nq(1) >= 0)		/* empty results queue */
		;
	if (using_stdout)
		fflush(stdout);
	if (account < accumulate) {
		error(WARNING, "partial accumulation in final record");
		free_binq(out_bq);		/* XXX just ignore it */
		out_bq = NULL;
	}
	free_binq(NULL);			/* clean up */
	lu_done(&ofiletab);
	if (raysleft)
		error(USER, "unexpected EOF on input");

#if defined(_WIN32) || defined(_WIN64)
	free(orgdir);
#endif

}

#if defined(_WIN32) || defined(_WIN64)

/* Modified parental loop for full accumulation mode (-c 0) */
void
feeder_loop()
{
	static int	ignore_warning_given = 0;
	int			ninq =0;
	FVECT		*orgdir = (FVECT *)malloc(sizeof(FVECT)*2*MAXIQ);
	FVECT		terminator[2];
	int			i, n;

	if (!orgdir)
		error(SYSTEM, "out of memory in feeder_loop()");
	memset(terminator, 0, sizeof(FVECT)*2);
	/* load rays from stdin & process */
#ifdef getc_unlocked
	flockfile(stdin);		/* avoid lock/unlock overhead */
#endif
	while (getvec(orgdir[2*ninq]) == 0 && getvec(orgdir[2*ninq+1]) == 0) {
		if (orgdir[2*ninq+1][0] == 0.0 &&	/* asking for flush? */
			(orgdir[2*ninq+1][1] == 0.0) &
			(orgdir[2*ninq+1][2] == 0.0)) {
			if (!ignore_warning_given++)
				error(WARNING, "dummy ray(s) ignored during accumulation\n");
			continue;
		}
		if (++ninq >= MAXIQ) {
			i = next_child_nq(0);		/* manages output */
			n = sizeof(FVECT) * 2 * ninq;	/*give assignment */
			if (writebuf(kidpr[i].w, orgdir, n) != n)
				error(SYSTEM, "pipe write error");
			if (writebuf(kidpr[i].w, terminator, sizeof(FVECT)*2) != sizeof(FVECT)*2)
				error(SYSTEM, "pipe write error");
			kida[i].r1 = lastray + 1;
			lastray += kida[i].nr = ninq;
			if (lastray < lastdone)		/* RNUMBER wrapped */
				lastdone = lastray = 0;
			ninq = 0;
		}
		if (!morays())
			break;				/* preemptive EOI */
	}
	if (ninq) {				/* polish off input */
		i = next_child_nq(0);		/* manage output */
		n = sizeof(FVECT)*2 * ninq;
		if (writebuf(kidpr[i].w, orgdir, n) != n)
			error(SYSTEM, "pipe write error");
		if (writebuf(kidpr[i].w, terminator, sizeof(FVECT)*2) != sizeof(FVECT)*2)
			error(SYSTEM, "pipe write error");
		kida[i].r1 = lastray + 1;
		lastray += kida[i].nr = ninq;
		ninq = 0;
	}
	while (next_child_nq(1) >= 0)		/* empty results queue */
		;
	if (recover && out_bq)
		queue_modifiers();
	end_children(0);			/* free up file descriptors */
	nchild = 0;
	free(orgdir);
	for (i = 0; i < nmods; i++)
		mod_output(out_bq ? out_bq->mca[i] :
			(MODCONT *)lu_find(&modconttab,modname[i])->data);
	end_record();
	free_binq(out_bq);			/* clean up */
	lu_done(&ofiletab);
	if (raysleft)
		error(USER, "unexpected EOF on input");
}

#else

/* Wait for the next available child by monitoring "to" pipes */
static int
next_child_ready()
{
	fd_set			writeset, errset;
	int			i, n;

	for (i = nchild; i--; )		/* see if there's one free first */
		if (!kida[i].nr)
			return(i);
					/* prepare select() call */
	FD_ZERO(&writeset); FD_ZERO(&errset);
	n = 0;
	for (i = nchild; i--; ) {
		FD_SET(kidpr[i].w, &writeset);
		FD_SET(kidpr[i].r, &errset);
		if (kidpr[i].w >= n)
			n = kidpr[i].w + 1;
		if (kidpr[i].r >= n)
			n = kidpr[i].r + 1;
	}
	errno = 0;
	n = select(n, NULL, &writeset, &errset, NULL);
	if (n < 0)
		error(SYSTEM, "select() error in next_child_ready()");
	n = -1;				/* identify waiting child */
	for (i = nchild; i--; ) {
		if (FD_ISSET(kidpr[i].r, &errset))
			error(USER, "rendering process died");
		if (FD_ISSET(kidpr[i].w, &writeset))
			kida[n = i].nr = 0;
	}
	return(n);			/* first available child */
}


/* Modified parental loop for full accumulation mode (-c 0) */
void
feeder_loop()
{
	static int	ignore_warning_given = 0;
	int		ninq = 0;
	FVECT		orgdir[2*MAXIQ];
	int		i, n;
					/* load rays from stdin & process */
#ifdef getc_unlocked
	flockfile(stdin);		/* avoid lock/unlock overhead */
#endif
	while (getvec(orgdir[2*ninq]) == 0 && getvec(orgdir[2*ninq+1]) == 0) {
		if (orgdir[2*ninq+1][0] == 0.0 &&	/* asking for flush? */
				(orgdir[2*ninq+1][1] == 0.0) &
				(orgdir[2*ninq+1][2] == 0.0)) {
			if (!ignore_warning_given++)
				error(WARNING,
				"dummy ray(s) ignored during accumulation\n");
			continue;
		} 
		if (++ninq >= MAXIQ) {
			i = next_child_ready();		/* get eager child */
			n = sizeof(FVECT)*2 * ninq;	/* give assignment */
			if (writebuf(kidpr[i].w, orgdir, n) != n)
				error(SYSTEM, "pipe write error");
			kida[i].r1 = lastray+1;
			lastray += kida[i].nr = ninq;
			if (lastray < lastdone)		/* RNUMBER wrapped? */
				lastdone = lastray = 0;
			ninq = 0;
		}
		if (!morays())
			break;				/* preemptive EOI */
	}
	if (ninq) {				/* polish off input */
		i = next_child_ready();
		n = sizeof(FVECT)*2 * ninq;
		if (writebuf(kidpr[i].w, orgdir, n) != n)
			error(SYSTEM, "pipe write error");
		kida[i].r1 = lastray+1;
		lastray += kida[i].nr = ninq;
		ninq = 0;
	}
	memset(orgdir, 0, sizeof(FVECT)*2);	/* get results */
	for (i = nchild; i--; ) {
		writebuf(kidpr[i].w, orgdir, sizeof(FVECT)*2);
		queue_results(i);
	}
	if (recover)				/* and from before? */
		queue_modifiers();
	end_children(0);			/* free up file descriptors */
	for (i = 0; i < nmods; i++)
		mod_output(out_bq->mca[i]);	/* output accumulated record */
	end_record();
	free_binq(out_bq);			/* clean up */
	out_bq = NULL;
	free_binq(NULL);
	lu_done(&ofiletab);
	if (raysleft)
		error(USER, "unexpected EOF on input");
}

#endif /* !(_WIN32 || _WIN64) */
