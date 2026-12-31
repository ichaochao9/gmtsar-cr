/*	$Id: phasediff.c 109 2015-01-19 23:01:24Z sandwell $	*/
/***************************************************************************
 * phasediff reads two complex SAR_SLC images and computes the phase       *
 * difference of the images removing the effects of the curved earth       *
 * and optionally the topography. Orbit information is provided in the     *
 * second PRM-file.                                                        *
 * The baseline changes linearly between the start and end of the image.   *
 * This linear baseline model is appropriate for a single frame but higher *
 * order terms are needed for long swaths of data.                         *
 * Model phase can also be removed as an option.                           *
 * The images should be matched to a level that will                       *
 * produce interference fringes and must be the same size.                 *
 ***************************************************************************/

/***************************************************************************
 * Creator:  David T. Sandwell  and Evelyn J. Price                        *
 *           (Scripps Institution of Oceanography)                         *
 * Date   :  7/7/95                                                        *
 * Rewritten: Rob Mellors (San Diego State University)                     *
 * Date   :  11/7/09                                                       *
 ***************************************************************************/

/***************************************************************************
 * Modification history:                                                   *
 *                                                                         *
 * DATE                                                                    *
 *                                                                         *
 * 11/18/96     Changed sign of earth flattening phase to fit with signs   *
 *              of baseline estimates.                                     *
 * 11/18/96     Changed to read GIPS headers to gather parameters.         *
 * 11/21/96     Changed to update baseline estimate.                       *
 * 06/19/97     Changed to NOT update baseline parameters                  *
 * 06/25/97     Changed to change baseline along the frame                 *
 * 03/10/99     Changed to remove reference phase due to topography        *
 * 04/06/01     Changed to remove model or other known phase               *
 * 06/21/02     Changed to scale the interferogram by 1/sqrt(amp)          *
 * 08/16/06     Changed to use the topo_ra to shift the range              *
 *              coordinate of the repeat image for long baselines.         *
 * 07/02/08     provide ability to shift topo_ra                           *
 * 07/11/08     Added spacecraft height start and end to make phase        *
 *              continuous across patches                                  *
 * 09/18/08     Added TEC_start and TEC_end to account for the ionosphere  *
 * 08/18/09     Added small correction to the phase for the elevation-     *
 *              dependent range shift, important for long baselines        *
 * 11/07/09     Code rewritten by RJM to read PRM-files and write grd-files*
 * 04/24/10     changed calc_phase subroutine based on pdiff.c             *
 *              changed the phase calculation part to match pdiff.c        *
 *              this change is to account for slight range change due to   *
 *              topography, which is accounted for in pdiff.c              *
 * 10/23/10     changed calc_phase to calc_drho and completely rewrote     *
 *              the topographic phase correction to use all the nonlinear  *
 *              terms.
 ***************************************************************************
 * FIX LOG (2026-07, local patch, base = gmtsar master / SVN r109):        *
 *                                                                         *
 * [F1] calc_drho(): removed the spurious "- Bx*Bx" term (added 2018-09-26 *
 *      upstream, commit 6e1c3fe65e). For a coregistered zero-Doppler SLC  *
 *      pair the along-track baseline Bx must NOT enter the range          *
 *      difference at all; for a same-instant geometry it would enter as   *
 *      "+ Bx*Bx". The negative sign matches NEITHER geometry and injects  *
 *      a range error of -Bx^2/rho, i.e. a residual phase of               *
 *      (4*pi/lambda)*Bx^2/rho that varies along azimuth as Bx(t)^2 and    *
 *      breaks triplet phase closure.                                      *
 * [F2] main(): long-baseline (>1000 m) spline range-shift branch shifted  *
 *      the IMAGINARY part using the REAL data array in evals_()           *
 *      (copy-paste bug) -> imaginary channel corrupted. Fixed to imag.    *
 * [F3] main(): earth-curvature/model phase correction was gated by        *
 *      topoflag only; now runs when (topoflag || modelflag) so that the   *
 *      documented behaviour ("removing the effects of the curved earth")  *
 *      holds and -model works without -topo.                              *
 * [F4] main(): topo/model subsampling indices used double division with   *
 *      truncation (k/xdect). Replaced by exact integer decimation factors *
 *      derived from the (already validated) grid dimensions.              *
 * [F5] main(): first_line > 0 used to drive the row index j beyond the    *
 *      allocated ydim rows of the output grids (heap overflow) and beyond *
 *      the topo grid (out-of-bounds read). Now refuses to run with a      *
 *      clear message instead of silently corrupting memory.               *
 * [F6] calc_drho(): corrected die() message ("cost >= 0" -> "cost >= 1"). *
 *                                                                         *
 * [ORBIT] (2026-07, SPEC_orbit_exact section D): new CLI option -orbit    *
 *      (no argument). With -orbit the per-line Bh/Bv/Bx + quadratic       *
 *      height parametric model and the calc_drho() call are replaced by   *
 *      an orbit-exact zero-Doppler slant-range difference computed from   *
 *      the two LED precise orbits named by the led_file keys of BOTH      *
 *      PRMs (SPEC_orbit_exact section A). Without -orbit the code path    *
 *      is line-by-line identical to phasediff_fixed.c (all changes are    *
 *      additive branches gated by orbitflag).                             *
 * [REF] (2026-07): new CLI option -ref ref.PRM (requires -orbit). The     *
 *      ground points T are then built on the REFERENCE (super-master)     *
 *      PRM's range/azimuth grid (its led_file orbit + fix_prm_params      *
 *      corrected near_range/stretch axis) instead of the pair master's    *
 *      grid, and BOTH sensors solve their own zero-Doppler epoch to T:    *
 *      drho = |T - S_slave(t_zs)| - |T - S_master(t_zm)|. All model legs  *
 *      of a triplet then live on the same grid as the single-master       *
 *      aligned data, so the closure telescopes exactly (the per-pair-     *
 *      master bookkeeping mismatch - e.g. a 25 px near_range/first_sample *
 *      offset between scenes - otherwise leaks into a range-going         *
 *      closure trend). With ref == pair master this reduces to -orbit.    *
 ***************************************************************************/
#include "gmtsar.h"
#include "orbit.h"

/* libgmtsar orbit API (read_orb.c / interpolate_orbit.c / utils.c); the
 * prototypes are repeated here exactly as used by SAT_baseline.c */
void read_orb(FILE *, struct SAT_ORB *);
void interpolate_SAT_orbit_slow(struct SAT_ORB *, double, double *, double *, double *, int *);
void get_seconds(struct PRM, double *, double *);

char *USAGE = "phasediff [GMTSAR] - Compute phase difference of two images\n\n"
              "\nUsage: "
              "phasediff ref.PRM rep.PRM [-topo topo_ra.grd] [-model "
              "modelphase.grd] [-imag imag.grd] [-real real.grd] [-orbit] [-ref ref.PRM]\n"
              "(topo_ra and model in GMT grd format; -orbit = orbit-exact zero-Doppler\n"
              "slant-range difference from the PRM led_file orbits, requires led_file\n"
              "in both PRMs; without -orbit the behaviour is unchanged; -ref ref.PRM\n"
              "(with -orbit) = build the model on the reference/super-master PRM grid\n"
              "so all pairs of a triplet share one range/azimuth axis, requires led_file\n"
              "in the ref PRM and matching grid dimensions)\n";

/*--------------------------------------------------------------*/
void calc_drho(int xdim, double *range, double *topo, double avet, double re, double height, double B, double alpha, double Bx,
               double *drho) {
	int k;
	/* EX: changing to long double for better precision */
	long double rho, sint, cost, cosa, sina, b;
	// long double term1,term2,c,c2,ret,ret2;
	long double term1, c, c2, ret, ret2;

	sina = sin(alpha);
	cosa = cos(alpha);
	c = re + height;
	c2 = c * c;
	b = B;
	(void)Bx; /* [F1] along-track baseline must not enter the zero-Doppler range
	           * difference (see FIX LOG); parameter kept for interface compatibility */
	for (k = 0; k < xdim; k++) {

		/* compute the look angle using equation (C26) in Appendix C */
		rho = range[k];
		ret = re + avet + topo[k];
		ret2 = ret * ret;
		cost = ((rho * rho + c2 - ret2) / (2. * rho * c));
		// thet = acos(cost);
		if (cost >= 1.)
			die("calc_drho", "cost >= 1"); /* [F6] message fixed */
		sint = sqrtl(1. - cost * cost);

		/* compute the range change using equation (c23) in Appendic C */
		// term1 = -B*(sint*cosa-cost*sina);
		// term2 = B*B*(cost*cosa+sint*sina)*(cost*cosa+sint*sina)/(2.*rho);
		// drho[k] = term1 + term2;

		/* Full nonlinear (exact) range change, cross-track geometry only.
		 * For a coregistered pair of zero-Doppler SLCs the interferometric
		 * phase is set by each sensor's OWN zero-Doppler range to the target;
		 * the along-track baseline offset Bx is fully absorbed by the azimuth
		 * alignment and must not appear here. (For reference: a same-instant
		 * geometry would require "+ Bx*Bx" instead - the pre-fix code used
		 * "- Bx*Bx", which matches neither geometry and breaks phase closure.)
		 */
		term1 = rho * rho + b * b - 2 * rho * b * (sint * cosa - cost * sina);
		drho[k] = -rho + sqrtl(term1);
	}
}

/*--------------------------------------------------------------*/
void calc_average_topo(double *avet, int xdimt, int ydimt, float *topo) {
	double sumt;
	int k, nsum;

	sumt = 0.0;
	nsum = 0;

	/* compute the average topography, save the value, and remove it from the
	 * topography */
	for (k = 0; k < xdimt * ydimt; k++) {
		sumt += topo[k];
		nsum++;
	}
	*avet = sumt / nsum;
	for (k = 0; k < xdimt * ydimt; k++) {
		topo[k] = topo[k] - (float)*avet;
	}
	if (verbose)
		fprintf(stderr, " mean topo %lf\n", *avet);
}

/***************************************************************************
 * [ORBIT] -orbit mode: orbit-exact zero-Doppler slant-range difference    *
 * (SPEC_orbit_exact section A, port of the validated Python               *
 * compute_orbit_exact() in prm_baseline.py).                              *
 *                                                                         *
 * Per azimuth line j:                                                     *
 *   t_m = t0m + j*dt_m, [t0m, t1m] from get_seconds on the master PRM AS  *
 *        READ (no fix_prm_params - get_seconds applies the                *
 *        ashift/sub_int_a/nrows corrections itself, so calling it on the  *
 *        fixed PRM would double-count them, a ~13 ms line-time bias);     *
 *   S_m/V_m from the master LED Hermite interpolator, c = |S_m| REPLACES  *
 *        the RE + height(t) quadratic model;                              *
 *   theta_k: cos(theta) = (rho^2 + c^2 - r^2)/(2*rho*c) with              *
 *        r = RE + avet + topo[k] (topo handling identical to calc_drho);  *
 *   orbit frame (SAT_baseline.c radar_look convention):                   *
 *        e_y = -unit(S_m) (nadir), e_x = unit(V_m) (along-track),         *
 *        e_z = e_x x e_y;  look l = (0, cos, -sin), lookdir L: +sin;      *
 *   T_k = S_m + rho_k * glob (glob = look rotated to ECEF);               *
 *   the slave zero-Doppler epoch t_s solves f(t) = (T_mid - S_s(t)).V_s(t)*
 *        = 0 by Newton with the EXACT slope f' = -|V_s|^2 +               *
 *        (T_mid - S_s).A_s, <= 8 iterations to |f|/|V|^2 < 1e-9 s;        *
 *   drho[k] = |T_k - S_s(t_s)| - rho[k].                                  *
 *                                                                         *
 * Velocity/acceleration: interpolate_SAT_orbit_slow only returns the      *
 * position, so V (and A) are obtained here by +/-0.05 s central           *
 * differences of the Hermite positions (task-permitted alternative to     *
 * Hermite-interpolating the velocity columns; this is the C analog of the *
 * Python hermite_vel, which differentiates the same quintic Hermite       *
 * interpolant - for 10 s LED sampling the two agree far below what the    *
 * Newton solve and the zero-Doppler condition require).                   *
 * LED absolute epochs: pt = 86400*id + sec + k*dsec - same-year           *
 * assumption (PRM SC_clock_start and the LED id are day-of-year based,    *
 * so master and slave must lie in the same calendar year, exactly as in   *
 * SAT_baseline.c).                                                        *
 ***************************************************************************/
#define ORBIT_VEL_H 0.05     /* central-difference half step [s] for V and A */
#define ORBIT_NEWTON_TOL 1e-9 /* zero-Doppler Newton convergence [s] */

struct ORBEXACT {
	struct SAT_ORB *orb_m, *orb_s; /* master/slave LED orbits */
	double t0m, t1m, t0s, t1s;     /* scene windows from get_seconds (raw PRMs) */
	double dt_m;                   /* master line spacing (t1m - t0m)/(ydim - 1) */
	double ts_offset;              /* first-line t_s guess: (t0s - t0m) [+ B_offset_start/SC_vel] */
	double ts_prev;                /* previous line t_s (Newton warm start) */
	double re, avet;               /* master earth radius + mean topo */
	int have_prev, left;           /* warm-start flag; lookdir == L */
	char orbdir[8], lookdir[8];    /* slave PRM strings, for the get_sign diagnostic */
	/* [REF] -ref mode: ground points on the reference (super-master) grid */
	int use_ref;                   /* -ref given */
	struct SAT_ORB *orb_r;         /* reference LED orbit (from the ref PRM led_file) */
	double t0r, t1r, dt_r;         /* reference scene window and line spacing */
	double nr_ref, drange_ref;     /* reference range axis (fix_prm_params corrected) */
	double stretch_ref, astretch_ref;
	double re_ref;                 /* reference earth radius */
	int left_ref;                  /* reference lookdir == L */
	double ts_off_m, ts_off_s;     /* first-line zero-Doppler guesses vs the ref clock */
	double ts_prev_m;              /* master warm start (slave uses ts_prev above) */
	int have_prev_m;
};

/* position at absolute epoch t (libgmtsar 6-point Hermite) */
static void orbit_pos(struct SAT_ORB *orb, double t, double p[3]) {
	int ir;
	interpolate_SAT_orbit_slow(orb, t, &p[0], &p[1], &p[2], &ir);
}

/* velocity: +/-0.05 s central difference of the Hermite positions (see header) */
static void orbit_vel(struct SAT_ORB *orb, double t, double v[3]) {
	int k;
	double p1[3], p2[3];
	orbit_pos(orb, t - ORBIT_VEL_H, p1);
	orbit_pos(orb, t + ORBIT_VEL_H, p2);
	for (k = 0; k < 3; k++)
		v[k] = (p2[k] - p1[k]) / (2.0 * ORBIT_VEL_H);
}

/* acceleration: central difference of the velocity (same half step); only
 * used in the small (T_mid - S_s).A_s correction of the Newton slope */
static void orbit_acc(struct SAT_ORB *orb, double t, double a[3]) {
	int k;
	double v1[3], v2[3];
	orbit_vel(orb, t - ORBIT_VEL_H, v1);
	orbit_vel(orb, t + ORBIT_VEL_H, v2);
	for (k = 0; k < 3; k++)
		a[k] = (v2[k] - v1[k]) / (2.0 * ORBIT_VEL_H);
}

/* ground point T = S_m + rho*glob for one pixel (SPEC A.3); cost >= 1 dies
 * with the same semantics as calc_drho */
static void orbit_ground_point(double Sm[3], double Vm[3], double rho, double r, int left, double T[3]) {
	int k;
	double c, vn, cost, sint, lz, ex[3], ey[3], ez[3];

	c = sqrt(Sm[0] * Sm[0] + Sm[1] * Sm[1] + Sm[2] * Sm[2]); /* orbit radius: replaces RE + height(t) */
	cost = (rho * rho + c * c - r * r) / (2.0 * rho * c);
	if (cost >= 1.)
		die("orbit_exact drho", "cost >= 1");
	sint = sqrt(1.0 - cost * cost);

	/* orbit frame (SAT_baseline.c convention): e_y = -unit(S_m) nadir,
	 * e_x = unit(V_m) along-track, e_z = e_x x e_y */
	vn = sqrt(Vm[0] * Vm[0] + Vm[1] * Vm[1] + Vm[2] * Vm[2]);
	for (k = 0; k < 3; k++) {
		ex[k] = Vm[k] / vn;
		ey[k] = -Sm[k] / c;
	}
	ez[0] = ex[1] * ey[2] - ex[2] * ey[1];
	ez[1] = ex[2] * ey[0] - ex[0] * ey[2];
	ez[2] = ex[0] * ey[1] - ex[1] * ey[0];

	/* radar look vector l = (0, cos, -sin) (lookdir L: +sin) rotated to ECEF */
	lz = left ? sint : -sint;
	for (k = 0; k < 3; k++)
		T[k] = Sm[k] + rho * (cost * ey[k] + lz * ez[k]);
}

/* slave zero-Doppler epoch for one line (SPEC A.4): Newton on
 * f(t) = (T_mid - S_s(t)).V_s(t) = 0 with the exact slope
 * f' = -|V_s|^2 + (T_mid - S_s).A_s, <= 8 iterations to |step| < 1e-9 s.
 * First line: t_s = t_m + ts_offset; later lines warm-start from ts_prev. */
static double orbit_zero_doppler(struct ORBEXACT *ox, double t_m, double Tmid[3]) {
	int it, k;
	double ts, f, fp, step, Ss[3], Vs[3], As[3], d[3];

	ts = ox->have_prev ? ox->ts_prev : t_m + ox->ts_offset;
	ox->have_prev = 1;
	for (it = 0; it < 8; it++) {
		orbit_pos(ox->orb_s, ts, Ss);
		orbit_vel(ox->orb_s, ts, Vs);
		orbit_acc(ox->orb_s, ts, As);
		for (k = 0; k < 3; k++)
			d[k] = Tmid[k] - Ss[k];
		f = 0.0;
		fp = 0.0;
		for (k = 0; k < 3; k++) {
			f += d[k] * Vs[k];
			fp += Vs[k] * Vs[k] - d[k] * As[k];
		}
		fp = -fp; /* f' = -|V_s|^2 + (T_mid - S_s).A_s */
		if (!(fabs(fp) > 1.0))
			die("orbit_zero_doppler", "singular Newton slope");
		step = -f / fp;
		ts += step;
		if (fabs(step) < ORBIT_NEWTON_TOL)
			break;
	}
	ox->ts_prev = ts;
	return ts;
}

/* exact drho for one line: drho[k] = |T_k - S_s(t_s)| - rho[k] */
static void orbit_exact_drho(struct ORBEXACT *ox, double Sm[3], double Vm[3], double ts, int xdim, double *rho,
                             double *topo, double *drho) {
	int k;
	double Ss[3], T[3], dx, dy, dz;

	orbit_pos(ox->orb_s, ts, Ss);
	for (k = 0; k < xdim; k++) {
		orbit_ground_point(Sm, Vm, rho[k], ox->re + ox->avet + topo[k], ox->left, T);
		dx = T[0] - Ss[0];
		dy = T[1] - Ss[1];
		dz = T[2] - Ss[2];
		drho[k] = sqrt(dx * dx + dy * dy + dz * dz) - rho[k];
	}
}

/* [REF] generic zero-Doppler solver for an arbitrary sensor: same Newton
 * scheme as orbit_zero_doppler but with the orbit, first guess and warm-start
 * state passed explicitly so it can serve both the master and the slave.
 * First line: pass ts_prev = t_r + offset, *have_prev = 0 (ts_prev is then
 * used as the plain first guess); later lines warm-start from *ts_prev. */
static double orbit_zero_doppler_gen(struct SAT_ORB *orb, double ts, double Tmid[3], double *ts_prev,
                                     int *have_prev) {
	int it, k;
	double f, fp, step, Ss[3], Vs[3], As[3], d[3];

	if (*have_prev)
		ts = *ts_prev;
	*have_prev = 1;
	for (it = 0; it < 8; it++) {
		orbit_pos(orb, ts, Ss);
		orbit_vel(orb, ts, Vs);
		orbit_acc(orb, ts, As);
		for (k = 0; k < 3; k++)
			d[k] = Tmid[k] - Ss[k];
		f = 0.0;
		fp = 0.0;
		for (k = 0; k < 3; k++) {
			f += d[k] * Vs[k];
			fp += Vs[k] * Vs[k] - d[k] * As[k];
		}
		fp = -fp; /* f' = -|V|^2 + (T_mid - S).A */
		if (!(fabs(fp) > 1.0))
			die("orbit_zero_doppler_gen", "singular Newton slope");
		step = -f / fp;
		ts += step;
		if (fabs(step) < ORBIT_NEWTON_TOL)
			break;
	}
	*ts_prev = ts;
	return ts;
}

/* [REF] exact drho on the reference grid: T_k is built from the REFERENCE
 * sensor state (Sr, Vr) and the reference range axis rho[k]; both the master
 * and the slave ranges are the exact slant ranges at their own zero-Doppler
 * epochs, drho[k] = |T_k - S_s(t_zs)| - |T_k - S_m(t_zm)|. Model legs of
 * every pair of a triplet then telescope exactly on the shared grid. */
static void orbit_exact_drho_ref(struct ORBEXACT *ox, double Sr[3], double Vr[3], double tzm, double tzs, int xdim,
                                 double *rho, double *topo, double *drho) {
	int k;
	double Sm[3], Ss[3], T[3], dx, dy, dz, rm;

	orbit_pos(ox->orb_m, tzm, Sm);
	orbit_pos(ox->orb_s, tzs, Ss);
	for (k = 0; k < xdim; k++) {
		orbit_ground_point(Sr, Vr, rho[k], ox->re_ref + ox->avet + topo[k], ox->left_ref, T);
		dx = T[0] - Sm[0];
		dy = T[1] - Sm[1];
		dz = T[2] - Sm[2];
		rm = sqrt(dx * dx + dy * dy + dz * dz);
		dx = T[0] - Ss[0];
		dy = T[1] - Ss[1];
		dz = T[2] - Ss[2];
		drho[k] = sqrt(dx * dx + dy * dy + dz * dz) - rm;
	}
}

/* verbose diagnostic (called every 1000 lines): decompose D = S_s(t_s) - S_m
 * into B(t)/alpha(t) with the SAT_baseline.c bh/bv (get_sign) convention */
static void orbit_diag(struct ORBEXACT *ox, double Sm[3], double Vm[3], double ts, int j) {
	int k;
	double Ss[3], D[3], B, c, vn, bv, disc, bh, alpha, bx, sign, u[3], ex[3];

	orbit_pos(ox->orb_s, ts, Ss);
	B = 0.0;
	for (k = 0; k < 3; k++) {
		D[k] = Ss[k] - Sm[k];
		B += D[k] * D[k];
	}
	B = sqrt(B);
	c = sqrt(Sm[0] * Sm[0] + Sm[1] * Sm[1] + Sm[2] * Sm[2]);
	vn = sqrt(Vm[0] * Vm[0] + Vm[1] * Vm[1] + Vm[2] * Vm[2]);
	bv = 0.0;
	for (k = 0; k < 3; k++) {
		u[k] = Sm[k] / c;
		ex[k] = Vm[k] / vn;
		bv += D[k] * u[k];
	}
	disc = B * B - bv * bv;
	if (disc < 0.0)
		disc = 0.0;
	/* get_sign (SAT_baseline.c): orbdir D, lookdir L, relative longitude */
	sign = 1.0;
	if (strncmp(ox->orbdir, "D", 1) == 0)
		sign = -sign;
	if (strncmp(ox->lookdir, "L", 1) == 0)
		sign = -sign;
	if (atan2(Ss[1], Ss[0]) < atan2(Sm[1], Sm[0]))
		sign = -sign;
	bh = sign * sqrt(disc);
	alpha = atan2(bv, bh) * 180.0 / PI;
	bx = 0.0;
	for (k = 0; k < 3; k++)
		bx += D[k] * ex[k];
	fprintf(stderr, " orbit j %6d  B %10.4f  alpha %9.5f  Bh %10.4f  Bv %10.4f  Bx %10.4f  ht %10.3f  t_s %.6f\n",
	        j, B, alpha, bh, bv, bx, c - ox->re, ts);
}

/* LED time-window guard: the get_seconds scene [t0, t1] must lie inside the
 * LED coverage [pt0, pt0 + (nd-1)*dsec] (1e-3 s tolerance; pt = 86400*id +
 * sec + k*dsec, same-year assumption) - no silent Hermite extrapolation */
static void orbit_check_window(struct SAT_ORB *orb, double t0, double t1, char *tag, char *led) {
	double pt0, pt1;
	pt0 = 86400.0 * orb->id + orb->sec;
	pt1 = pt0 + (orb->nd - 1) * orb->dsec;
	if (t0 < pt0 - 1e-3 || t1 > pt1 + 1e-3) {
		fprintf(stderr, "-orbit: %s scene window [%.6f, %.6f] s OUTSIDE LED coverage [%.6f, %.6f] s "
		                "(%s, nd=%d, dsec=%.3f s)\n",
		        tag, t0, t1, pt0, pt1, led, orb->nd, orb->dsec);
		die("-orbit: scene outside LED coverage", "");
	}
}

void print_prm_params(struct PRM p1, struct PRM p2) {
	fprintf(stderr, " SLC 1: num_rng_bins %d num_lines %d \n", p1.num_rng_bins, p1.num_lines);
	fprintf(stderr, " SLC 2: num_rng_bins %d num_lines %d \n", p2.num_rng_bins, p2.num_lines);
	fprintf(stderr, " lambda %f \n", p2.lambda);
	fprintf(stderr, " baseline_start %f \n", p2.baseline_start);
	fprintf(stderr, " baseline_end %f \n", p2.baseline_end);
	fprintf(stderr, " B_offset_start %f \n", p2.B_offset_start);
	fprintf(stderr, " B_offset_end %f \n", p2.B_offset_end);
	fprintf(stderr, " alpha_start %f \n", p2.alpha_start);
	fprintf(stderr, " alpha_end %f \n", p2.alpha_end);
	fprintf(stderr, " near_range %f \n", p2.near_range);
	fprintf(stderr, " rng_samp_rate %f \n", p2.fs);
	fprintf(stderr, " sc_clock_start %f \n", p2.SC_clock_start);
	fprintf(stderr, " sc_clock_stop %f \n", p2.SC_clock_stop);
	fprintf(stderr, " clock_start %f \n", p2.clock_start);
	fprintf(stderr, " clock_stop %f \n", p2.clock_stop);
	fprintf(stderr, " prf %f \n", p2.prf);
}

void fix_prm_params(struct PRM *p, char *s) {
	double delr;

	delr = SOL / p->fs / 2.0;

	/* this is the correction for the range and azimuth shifts of the re-aligned
	 * SLC images */
	//        if(p->sub_int_r < 0.) p->sub_int_r = 0.;
	//        if(p->sub_int_a < 0.) p->sub_int_a = 0.;
	p->near_range = p->near_range + (p->st_rng_bin - p->chirp_ext + p->rshift + p->sub_int_r - 1) * delr;
	p->SC_clock_start = p->SC_clock_start + (p->ashift + p->sub_int_a) / (p->prf * 86400.0) +
	                    (p->nrows - p->num_valid_az) / (2.0 * p->prf * 86400);
	p->SC_clock_stop = p->SC_clock_start + (p->num_valid_az * p->num_patches) / (p->prf * 86400.0);
}

/*--------------------------------------------------------------*/
/* read topo_ra and model files if provided			*/
/* must be in GMT binary grd format					*/
void read_optional_args(void *API, int argc, char **argv, struct PRM *tp, int *topoflag, struct PRM *mp, int *modelflag,
			char *imag_filename, char *real_filename) {
	int i;
	struct GMT_GRID *M = NULL, *T = NULL; /* Grid structures containing ->header and ->data */

	for (i = 3; i < argc; i++) {
		if (strcmp(argv[i], "-topo") == 0) {
			fprintf(stderr, "reading topo %s\n", argv[i + 1]);
			strcpy(tp->input_file, argv[i + 1]);
			if ((T = GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_HEADER_ONLY, NULL, tp->input_file,
			                       NULL)) == NULL)
				die("cannot open topofile", tp->input_file);
			tp->num_rng_bins = T->header->n_columns;
			tp->num_lines = T->header->n_rows;
			*topoflag = 1;
			i++;
			GMT_Destroy_Data(API, &T);
		}

		if (strcmp(argv[i], "-model") == 0) {
			fprintf(stderr, "reading model %s\n", argv[i + 1]);
			strcpy(mp->input_file, argv[i + 1]);
			if ((M = GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_HEADER_ONLY, NULL, mp->input_file,
			                       NULL)) == NULL)
				die("cannot open model file", mp->input_file);
			mp->num_rng_bins = M->header->n_columns;
			mp->num_lines = M->header->n_rows;
			*modelflag = 1;
			i++;
			GMT_Destroy_Data(API, &M);
		}

		if (strncmp(argv[i], "-imag", strlen("-imag")) == 0) {
			snprintf(imag_filename, 128, "%s", argv[i + 1]);
		}

		if (strncmp(argv[i], "-real", strlen("-real")) == 0) {
			snprintf(real_filename, 128, "%s", argv[i + 1]);
		}
	}
}

fcomplex Cexpd (double theta) {
  fcomplex z;
  z.r = cos(theta);
  z.i = sin(theta);
  return z;
}

int main(int argc, char **argv) {
	int j, k, istart;
	int ii, orbitflag = 0; /* [ORBIT] -orbit flag and argv scan index */
	int topoflag, modelflag;
	int xdim = 0, ydim = 0; /* size of SLC file */
	int ydim_start;         /* start of SLC filesize */
	int xt, yt;             /* size of topo file, increment */
	int xm, ym;             /* size of model file, increment */
	int idec_tx = 1, idec_ty = 1; /* [F4] exact integer decimation factors: topo */
	int idec_mx = 1, idec_my = 1; /* [F4] exact integer decimation factors: model */
	uint64_t left_node;
	short *d1 = NULL, *d2 = NULL; /* pointers to input data files */
	double *xs = NULL, *shft = NULL, *ss = NULL, *as = NULL, *topo2 = NULL;
	double *real = NULL, *imag = NULL, *range = NULL, *drho = NULL, *drho0 = NULL;
	double drange, dt, tspan, time, time2;
	double ht0, htc, htf, dht, ddht, height;
	double alpha, cnst, pha, avet;
	double B, Bh, Bv, dBh, dBv, ddBh, ddBv;

	double Bx, dBx, ddBx, Bx0, Bxc, Bxf;

	double Bh0, Bhc, Bhf, Bv0, Bvc, Bvf;
	double ys, test, inc[2], wesn[4];
	double xdect, ydect, xdecm, ydecm, rdumt;
	FILE *SLCfile1 = NULL, *SLCfile2 = NULL;
	char imag_filename[128] = "imag.grd=bf";
	char real_filename[128] = "real.grd=bf";
	fcomplex *intfp = NULL, *iptr1 = NULL, *iptr2 = NULL, pshif;
	struct PRM p1, p2, tp, mp;
	void *API = NULL;                       /* GMT control structure */
	struct GMT_GRID *M = NULL, *T = NULL;   /* Grid structures containing ->header and ->data */
	struct GMT_GRID *RE = NULL, *IM = NULL; /* For the real and imaginary grids */

	double *range2 = NULL;

	/* [ORBIT] orbit-exact mode state */
	struct SAT_ORB orb_m, orb_s; /* master/slave LED orbits */
	struct ORBEXACT ox;
	double vel_orb = 0.0;                   /* SC_vel for the first-line t_s guess */
	double t_m_line = 0.0, ts_line = 0.0;   /* per-line master epoch / slave zero-Doppler epoch */
	double Sm[3], Vm[3], Tmid[3];           /* per-line master state + mid-range ground point */

	/* [REF] -ref mode state */
	int refflag = 0;                        /* -ref ref.PRM given (requires -orbit) */
	char ref_prm_file[256] = "";            /* reference (super-master) PRM */
	struct SAT_ORB orb_r;                   /* reference LED orbit */
	double *range_ref = NULL;               /* per-line reference range axis */
	double t_r_line = 0.0, tzm_line = 0.0;  /* per-line ref epoch / master zero-Doppler epoch */
	double Sr[3], Vr[3];                    /* per-line reference sensor state */

	/* Begin: Initializing new GMT session */
	if ((API = GMT_Create_Session(argv[0], 0U, 0U, NULL)) == NULL)
		return EXIT_FAILURE;

	verbose = 0;
	topoflag = modelflag = 0;
	xdect = ydect = 1.0;
	xdecm = ydecm = 1.0;
	avet = 0.0;
	ydim_start = 0;

	if (argc < 3)
		die(USAGE, "");

	/* [ORBIT] scan for the -orbit flag (no argument) */
	for (ii = 3; ii < argc; ii++)
		if (strcmp(argv[ii], "-orbit") == 0)
			orbitflag = 1;

	/* [REF] scan for the -ref option (takes the reference PRM filename) */
	for (ii = 3; ii < argc; ii++)
		if (strcmp(argv[ii], "-ref") == 0) {
			if (ii + 1 >= argc)
				die(USAGE, "");
			refflag = 1;
			snprintf(ref_prm_file, 256, "%s", argv[ii + 1]);
		}
	if (refflag && !orbitflag)
		die("-ref requires -orbit", ref_prm_file);

	/* read prm file into two pointers */
	get_prm(&p1, argv[1]);
	get_prm(&p2, argv[2]);

	if (verbose)
		fprintf(stderr, "near range: %lf %lf \n", p1.near_range, p2.near_range);

	if (argc > 3)
		read_optional_args(API, argc, argv, &tp, &topoflag, &mp, &modelflag, imag_filename, real_filename);

	if (debug)
		print_prm_params(p1, p2);
	/* [ORBIT] -orbit does not use the parametric baseline model, so the
	 * baseline_start guard only applies to the default path (original two
	 * lines below are intentionally left un-indented so the diff against
	 * phasediff_fixed.c stays purely additive) */
	if (!orbitflag)
	if (p2.baseline_start < -9000)
		die("baseline < -9000 not set ?", "");

	/* near_range, SC_clock_start, and SC_clock_stop need to be changed */
	fix_prm_params(&p1, argv[1]);
	fix_prm_params(&p2, argv[2]);

	if (verbose)
		fprintf(stderr, "near range: %lf %lf \n", p1.near_range, p2.near_range);

	/* open SLC files */
	if ((SLCfile1 = fopen(p1.SLC_file, "r")) == NULL)
		die("Can't open SLCfile", p1.SLC_file);
	if ((SLCfile2 = fopen(p2.SLC_file, "r")) == NULL)
		die("Can't open SLCfile", p2.SLC_file);

	/* set width and length */
	/* check dimensions of the two SLC files */
	if (p1.num_rng_bins == p2.num_rng_bins) {
		xdim = p1.num_rng_bins;
	}
	else {
		die("The dimensions of range do not match", "");
	}

	if (p1.num_patches * p1.num_valid_az == p2.num_patches * p2.num_valid_az) {
		ydim = p1.num_patches * p1.num_valid_az;
	}
	else {
		die("The dimensions of azimuth do not match", "");
	}
	fprintf(stderr, " xdim %d, ydim %d \n", xdim, ydim);

	/* set heights */
	htc = p1.ht;
	ht0 = p1.ht_start;
	htf = p1.ht_end;

	inc[GMT_X] = inc[GMT_Y] = 1.0; /* Pixels */
	wesn[GMT_XLO] = 0.0;
	wesn[GMT_XHI] = inc[GMT_X] * xdim;
	wesn[GMT_YLO] = 0.0;
	wesn[GMT_YHI] = inc[GMT_Y] * ydim;
	if ((RE = GMT_Create_Data(API, GMT_IS_GRID, GMT_IS_SURFACE, GMT_GRID_ALL, NULL, wesn, inc, GMT_GRID_PIXEL_REG, 0, NULL)) ==
	    NULL)
		die("could not allocate grid header", "");
	if (GMT_Set_Comment(API, GMT_IS_GRID, GMT_COMMENT_IS_REMARK, "real", RE))
		return EXIT_FAILURE;
	if ((IM = GMT_Create_Data(API, GMT_IS_GRID, GMT_IS_SURFACE, GMT_GRID_ALL, NULL, wesn, inc, GMT_GRID_PIXEL_REG, 0, NULL)) ==
	    NULL)
		die("could not allocate grid header", "");
	if (GMT_Set_Comment(API, GMT_IS_GRID, GMT_COMMENT_IS_REMARK, "imag", RE))
		return EXIT_FAILURE;

	/* allocate memory */
	drho = (double *)malloc(xdim * sizeof(double));
	drho0 = (double *)malloc(xdim * sizeof(double));
	range = (double *)malloc(xdim * sizeof(double));
	range2 = (double *)malloc(xdim * sizeof(double));

	intfp = (fcomplex *)malloc(xdim * sizeof(fcomplex));
	iptr1 = (fcomplex *)malloc(xdim * sizeof(fcomplex));
	iptr2 = (fcomplex *)malloc(xdim * sizeof(fcomplex));

	d1 = (short *)malloc(2 * xdim * sizeof(short));
	d2 = (short *)malloc(2 * xdim * sizeof(short));

	shft = (double *)malloc(xdim * sizeof(double));
	xs = (double *)malloc(xdim * sizeof(double));
	topo2 = (double *)malloc(xdim * sizeof(double));
	imag = (double *)malloc(xdim * sizeof(double));
	real = (double *)malloc(xdim * sizeof(double));
	ss = (double *)malloc(xdim * sizeof(double));
	as = (double *)malloc(xdim * sizeof(double));

	/* open and read topo file and allocate memory */
	if (topoflag) {
		if ((T = GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_HEADER_ONLY, NULL, tp.input_file, NULL)) ==
		    NULL)
			return EXIT_FAILURE;
		if (xdim % T->header->n_columns != 0 || ydim % T->header->n_rows != 0)
			die("The dimension SLC must be multiplication factor of the topo_ra", tp.input_file);
		if (GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_DATA_ONLY, NULL, tp.input_file, T) == NULL)
			return EXIT_FAILURE;
		rdumt = floor(T->header->z_max + 1.0);

		if (verbose)
			fprintf(stderr, "\n%s %s %d %d\n", T->header->title, tp.input_file, T->header->n_columns, T->header->n_rows);
		if (verbose)
			fprintf(stderr, "\n%f %f %f %f %f\n", T->header->wesn[GMT_XLO], T->header->wesn[GMT_YLO], T->header->inc[GMT_X],
			        T->header->inc[GMT_Y], rdumt);

		/* T->header->inc[GMT_X] or T->header->inc[GMT_Y] may be negative */
		xdect = fabs(T->header->inc[GMT_X]);
		ydect = fabs(T->header->inc[GMT_Y]);

		/* [F4] exact integer decimation factors (divisibility validated above) */
		idec_tx = xdim / T->header->n_columns;
		idec_ty = ydim / T->header->n_rows;

		/* calculate the average and remove the average from the topography */

		calc_average_topo(&avet, T->header->n_columns, T->header->n_rows, T->data);
		if (verbose)
			fprintf(stderr, " read topo file: average %f \n", avet);
	}

	/* open and read the model file and allocate the memory */

	if (modelflag) {
		if ((M = GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_HEADER_ONLY, NULL, mp.input_file, NULL)) ==
		    NULL)
			return EXIT_FAILURE;
		if (xdim % M->header->n_columns != 0 || ydim % M->header->n_rows != 0)
			die("The dimension SLC must be multiplication factor of the modelphase", mp.input_file);
		if (GMT_Read_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_DATA_ONLY, NULL, mp.input_file, M) == NULL)
			return EXIT_FAILURE;
		xdecm = fabs(M->header->inc[GMT_X]);
		ydecm = fabs(M->header->inc[GMT_Y]);

		/* [F4] exact integer decimation factors (divisibility validated above) */
		idec_mx = xdim / M->header->n_columns;
		idec_my = ydim / M->header->n_rows;
	}

	/* [ORBIT] setup: read both LED orbits, establish the scene time base from
	 * get_seconds on the PRMs AS READ, and guard the LED time windows */
	if (orbitflag) {
		FILE *ledfile;
		struct PRM p1raw, p2raw;
		if (strlen(p1.led_file) < 1)
			die("-orbit requires a led_file entry in the master PRM", argv[1]);
		if (strlen(p2.led_file) < 1)
			die("-orbit requires a led_file entry in the slave PRM", argv[2]);
		if ((ledfile = fopen(p1.led_file, "r")) == NULL)
			die("Can't open master led_file", p1.led_file);
		read_orb(ledfile, &orb_m);
		fclose(ledfile);
		if ((ledfile = fopen(p2.led_file, "r")) == NULL)
			die("Can't open slave led_file", p2.led_file);
		read_orb(ledfile, &orb_s);
		fclose(ledfile);
		if (orb_m.nd < 6 || orb_s.nd < 6)
			die("-orbit: LED files need >= 6 points for the 6-point Hermite interpolator", "");
		/* get_seconds applies the ashift/sub_int_a/nrows corrections itself, so
		 * it must see the PRM as read: p1/p2 have already been through
		 * fix_prm_params and reusing them would double-count the corrections
		 * (~13 ms line-time bias on real PRMs) - re-read the raw PRMs. */
		get_prm(&p1raw, argv[1]);
		get_prm(&p2raw, argv[2]);
		get_seconds(p1raw, &ox.t0m, &ox.t1m);
		get_seconds(p2raw, &ox.t0s, &ox.t1s);
		orbit_check_window(&orb_m, ox.t0m, ox.t1m, "master", p1.led_file);
		orbit_check_window(&orb_s, ox.t0s, ox.t1s, "slave", p2.led_file);
		ox.dt_m = (ox.t1m - ox.t0m) / (ydim - 1.0);
		ox.orb_m = &orb_m;
		ox.orb_s = &orb_s;
		ox.re = p1.RE;
		ox.avet = avet;
		ox.left = (strncmp(p1.lookdir, "L", 1) == 0);
		snprintf(ox.orbdir, 8, "%s", p2.orbdir);
		snprintf(ox.lookdir, 8, "%s", p2.lookdir);
		ox.have_prev = 0;
		/* SC_vel for the first-line t_s guess: slave PRM, else orbit speed */
		vel_orb = p2.vel;
		if (!(vel_orb > 100.0)) {
			double vv[3];
			orbit_vel(&orb_s, 0.5 * (ox.t0s + ox.t1s), vv);
			vel_orb = sqrt(vv[0] * vv[0] + vv[1] * vv[1] + vv[2] * vv[2]);
		}
		ox.ts_offset = ox.t0s - ox.t0m;
		if (p2.B_offset_start > -9000.0)
			ox.ts_offset += p2.B_offset_start / vel_orb;
		if (verbose)
			fprintf(stderr, " -orbit: master scene [%.6f, %.6f] s  slave scene [%.6f, %.6f] s  dt %.6f s\n",
			        ox.t0m, ox.t1m, ox.t0s, ox.t1s, ox.dt_m);

		/* [REF] -ref setup: read the reference PRM (raw + fix_prm_params
		 * corrected) and its LED orbit, establish the reference scene time base
		 * and range axis, and guard the LED window. The reference grid must
		 * match the SLC dimensions (the aligned data lives on this grid). */
		ox.use_ref = refflag;
		if (refflag) {
			struct PRM pr, prraw;
			get_prm(&pr, ref_prm_file);
			if (strlen(pr.led_file) < 1)
				die("-ref requires a led_file entry in the ref PRM", ref_prm_file);
			if ((ledfile = fopen(pr.led_file, "r")) == NULL)
				die("Can't open ref led_file", pr.led_file);
			read_orb(ledfile, &orb_r);
			fclose(ledfile);
			if (orb_r.nd < 6)
				die("-ref: ref LED file needs >= 6 points for the 6-point Hermite interpolator", "");
			get_prm(&prraw, ref_prm_file);
			get_seconds(prraw, &ox.t0r, &ox.t1r);
			orbit_check_window(&orb_r, ox.t0r, ox.t1r, "ref", pr.led_file);
			fix_prm_params(&pr, ref_prm_file);
			if (pr.num_rng_bins != xdim || pr.num_patches * pr.num_valid_az != ydim)
				die("-ref: ref PRM grid dimensions do not match the SLC", ref_prm_file);
			ox.dt_r = (ox.t1r - ox.t0r) / (ydim - 1.0);
			ox.nr_ref = pr.near_range;
			ox.drange_ref = SOL / (2.0 * pr.fs);
			ox.stretch_ref = pr.stretch_r;
			ox.astretch_ref = pr.a_stretch_r;
			ox.re_ref = pr.RE;
			ox.left_ref = (strncmp(pr.lookdir, "L", 1) == 0);
			ox.orb_r = &orb_r;
			/* first-line zero-Doppler guesses mapped onto each sensor's own
			 * clock (t_r + t0 - t0r = t0 on the first line); the slave guess
			 * additionally carries the B_offset correction as in -orbit */
			ox.ts_off_m = ox.t0m - ox.t0r;
			ox.ts_off_s = ox.t0s - ox.t0r;
			if (p2.B_offset_start > -9000.0)
				ox.ts_off_s += p2.B_offset_start / vel_orb;
			ox.have_prev_m = 0;
			range_ref = (double *)malloc(xdim * sizeof(double));
			if (range_ref == NULL)
				die("could not allocate range_ref", "");
			if (verbose)
				fprintf(stderr, " -ref: ref scene [%.6f, %.6f] s  dt %.6f s  near_range %.6f m\n", ox.t0r, ox.t1r,
				        ox.dt_r, ox.nr_ref);
		}
	}

	/*   compute the time span and the time spacing */

	tspan = 86400. * fabs(p2.SC_clock_stop - p2.SC_clock_start);
	dt = tspan / (ydim - 1);
	if (tspan < 0.01 || p2.prf < 0.01)
		die("check sc_clock_start, _end, or prf", "");

	/* setup the default parameters */

	drange = SOL / (2.0 * p2.fs);
	alpha = p2.alpha_start * PI / 180.0;
	cnst = -4.0 * PI / p2.lambda;

	for (k = 0; k < xdim; k++) {
		// range[k]=p1.near_range+k*drange;
		range[k] = p1.near_range + k * (1 + p1.stretch_r) * drange;
		topo2[k] = 0.;
		xs[k] = k;
	}

	/* calculate initial baselines */
	/*
	if (p2.SC_identity == 100) {

	    double tmpB = 0.0,alpha = 0.0;
	    tmpB = p2.baseline_start;
	    alpha = p2.alpha_start;
	    p2.baseline_start = sqrt(pow((p1.ashift+p1.sub_int_a -
	p2.ashift-p2.sub_int_a)*p2.vel/p2.prf,2)+pow(tmpB,2)); p2.alpha_start =
	acos(tmpB*sin(alpha*PI/180.0)/p2.baseline_start)/PI*180.0;

	    tmpB = p2.baseline_end;
	    alpha = p2.alpha_end;
	    p2.baseline_end = sqrt(pow((p1.ashift+p1.sub_int_a -
	p2.ashift-p2.sub_int_a)*p2.vel/p2.prf,2)+pow(tmpB,2)); p2.alpha_end =
	acos(tmpB*sin(alpha*PI/180.0)/p2.baseline_end)/PI*180.0;

	    tmpB = p2.baseline_center;
	    alpha = p2.alpha_center;
	    p2.baseline_center = sqrt(pow((p1.ashift+p1.sub_int_a -
	p2.ashift-p2.sub_int_a)*p2.vel/p2.prf,2)+pow(tmpB,2)); p2.alpha_center =
	acos(tmpB*sin(alpha*PI/180.0)/p2.baseline_center)/PI*180.0;
	}
	*/

	Bh0 = p2.baseline_start * cos(p2.alpha_start * PI / 180.0);
	Bv0 = p2.baseline_start * sin(p2.alpha_start * PI / 180.0);
	Bhf = p2.baseline_end * cos(p2.alpha_end * PI / 180.0);
	Bvf = p2.baseline_end * sin(p2.alpha_end * PI / 180.0);
	Bx0 = p2.B_offset_start;
	Bxf = p2.B_offset_end;

	/* first case is quadratic baseline model, second case is default linear model
	 */

	if (p2.baseline_center != NULL_DOUBLE || p2.alpha_center != NULL_DOUBLE || p2.B_offset_center != NULL_DOUBLE) {

		Bhc = p2.baseline_center * cos(p2.alpha_center * PI / 180.0);
		Bvc = p2.baseline_center * sin(p2.alpha_center * PI / 180.0);
		Bxc = p2.B_offset_center;

		dBh = (-3. * Bh0 + 4 * Bhc - Bhf) / tspan;
		dBv = (-3. * Bv0 + 4 * Bvc - Bvf) / tspan;
		ddBh = (2. * Bh0 - 4 * Bhc + 2 * Bhf) / (tspan * tspan);
		ddBv = (2. * Bv0 - 4 * Bvc + 2 * Bvf) / (tspan * tspan);

		dBx = (-3. * Bx0 + 4 * Bxc - Bxf) / tspan;
		ddBx = (2. * Bx0 - 4 * Bxc + 2 * Bxf) / (tspan * tspan);
	}
	else {
		dBh = (Bhf - Bh0) / tspan;
		dBv = (Bvf - Bv0) / tspan;
		dBx = (Bxf - Bx0) / tspan;
		ddBh = ddBv = ddBx = 0.0;
	}

	/* calculate height increment */
	dht = (-3. * ht0 + 4 * htc - htf) / tspan;
	ddht = (2. * ht0 - 4 * htc + 2 * htf) / (tspan * tspan);

	/* revise params in accordance with first_line 	*/
	if ((p1.first_line > 0) && (p2.first_line > 0))
		ydim_start = p1.first_line - 1;

	/* [F5] The original code lets the row index j run from ydim_start to
	 * ydim+ydim_start-1 while the output grids (and the topo grid) have only
	 * ydim (resp. ydim/idec_ty) rows: first_line > 0 caused out-of-bounds
	 * writes on RE->data/IM->data (heap corruption) and out-of-bounds reads
	 * on T->data. Refuse to run instead of silently corrupting memory. */
	if (ydim_start != 0)
		die("phasediff: first_line > 1 (sub-region processing) is not supported "
		    "(would index outside the output grids); please process the full frame or cut the SLC first",
		    "");

	/* now go through all the rows 		*/
	for (j = ydim_start; j < (ydim + ydim_start); j++) {

		for (k = 0; k < xdim; k++) {
			// range[k]=p1.near_range+k*drange;
			range2[k] = range[k] + j * p1.a_stretch_r * drange;
		}

		/* read data from complex i2 SLC 	*/
		read_SLC_short2float(SLCfile1, p1.SLC_file, d1, &iptr1[0], xdim, 1, DFACT);
		read_SLC_short2float(SLCfile2, p2.SLC_file, d2, &iptr2[0], xdim, 1, DFACT);

/* [F3] run the curvature/model phase correction whenever a topo OR a model
 * file is given (the curved-earth removal is part of this program's stated
 * purpose and -model must also work without -topo) */
if ((topoflag > 0) || (modelflag > 0)) {
		/* [F4] exact integer decimation (replaces truncation of double division) */
		if (topoflag)
			yt = j / idec_ty; /* for topo_ra */
		if (modelflag)
			ym = j / idec_my; /* for modelphase */

		/* [ORBIT] exact zero-Doppler drho from the two LED orbits: replaces the
		 * Bh/Bv/Bx + height parametric model and the calc_drho call below.
		 * Topo handling (mean removal avet, integer decimation) is identical. */
		if (orbitflag) {
			for (k = 0; k < xdim; k++) {
				shft[k] = 0.;
				if (topoflag) {
					xt = k / idec_tx; /* same decimation as the parametric branch */
					topo2[k] = T->data[xt + T->header->n_columns * yt];
				}
			}
			if (!ox.use_ref) {
			t_m_line = ox.t0m + j * ox.dt_m;
			orbit_pos(ox.orb_m, t_m_line, Sm);
			orbit_vel(ox.orb_m, t_m_line, Vm);
			/* mid-range ground point for the per-line zero-Doppler solve */
			orbit_ground_point(Sm, Vm, range2[xdim / 2], ox.re + ox.avet + topo2[xdim / 2], ox.left, Tmid);
			ts_line = orbit_zero_doppler(&ox, t_m_line, Tmid);
			orbit_exact_drho(&ox, Sm, Vm, ts_line, xdim, range2, topo2, drho);
			if (verbose && (j % 1000) == 0)
				orbit_diag(&ox, Sm, Vm, ts_line, j);
			}
			/* [REF] reference-grid branch: T from the ref sensor state and the
			 * ref range axis; both sensors get their exact zero-Doppler range */
			if (ox.use_ref) {
				for (k = 0; k < xdim; k++)
					range_ref[k] = ox.nr_ref + k * (1.0 + ox.stretch_ref) * ox.drange_ref +
					               j * ox.astretch_ref * ox.drange_ref;
				t_r_line = ox.t0r + j * ox.dt_r;
				orbit_pos(ox.orb_r, t_r_line, Sr);
				orbit_vel(ox.orb_r, t_r_line, Vr);
				/* mid-range ground point for the two per-line zero-Doppler solves */
				orbit_ground_point(Sr, Vr, range_ref[xdim / 2], ox.re_ref + ox.avet + topo2[xdim / 2], ox.left_ref,
				                   Tmid);
				tzm_line = orbit_zero_doppler_gen(ox.orb_m, t_r_line + ox.ts_off_m, Tmid, &ox.ts_prev_m,
				                                  &ox.have_prev_m);
				ts_line = orbit_zero_doppler_gen(ox.orb_s, t_r_line + ox.ts_off_s, Tmid, &ox.ts_prev,
				                                 &ox.have_prev);
				orbit_exact_drho_ref(&ox, Sr, Vr, tzm_line, ts_line, xdim, range_ref, topo2, drho);
				if (verbose && (j % 1000) == 0)
					fprintf(stderr, " -ref orbit j %6d  t_r %.6f  t_zm %.6f  t_zs %.6f\n", j, t_r_line, tzm_line,
					        ts_line);
			}
		}
		if (!orbitflag) {
		/* calculate the change in baseline and height along the frame if topoflag is on */
		time = j * dt;
		time2 = time * time;
		Bh = Bh0 + dBh * time + ddBh * time2;
		Bv = Bv0 + dBv * time + ddBv * time2;

		Bx = Bx0 + dBx * time + ddBx * time2;

		B = sqrt(Bh * Bh + Bv * Bv);
		alpha = atan2(Bv, Bh);
		height = ht0 + dht * time + ddht * time2;

		for (k = 0; k < xdim; k++) {
			shft[k] = 0.;
			if (topoflag) {
				xt = k / idec_tx; /* [F4] exact integer decimation */
				topo2[k] = T->data[xt + T->header->n_columns * yt];
			}
		}

		/* calculate the combined earth curvature and topography correction if topoflag is on */
		calc_drho(xdim, range2, topo2, avet, p1.RE, height, B, alpha, Bx, drho);
		} /* end if (!orbitflag) parametric baseline/height model */

		// if (j == 50) printf("drho = %.12f\n",drho[50]);

		/* loop over range to make topographic and model phase corrections */
		for (k = 0; k < xdim; k++) {
			//
			// iptr1[k].r = 1.0;
			// iptr1[k].i = 1.0;
			//

			intfp[k] = iptr1[k];
			pha = cnst * drho[k];

			if (modelflag) {
				xm = k / idec_mx; /* [F4] xm is increment for model phase. note they are all
				                     integers */
				pha = pha - M->data[xm + M->header->n_columns * ym];
			}
			// pshif = Cexpd(pha); switch to this if one wants calculation with further precision
			pshif = Cexp(pha);
			intfp[k] = Cmul(intfp[k], pshif);
		}
}
else {
        for (k = 0; k < xdim; k++) {
            intfp[k] = iptr1[k];
        }
}

		/* shift the range of the repeat image to improve image matching for very
		 * long baselines > 1000 m */
		if ((topoflag > 0) && (p2.baseline_start > 1000.0)) {

			/* compute the range change with no topography so the range shift can be
			 * determined for the spline */
			/* [ORBIT] drho0 = exact drho recomputed with the zeroed topo array
			 * (r = RE + avet: the zero-topography reference, matching the
			 * default branch where calc_drho adds avet with topo = 0); the
			 * same line's master state and t_s are reused (drho is stationary
			 * w.r.t. t_s at the zero-Doppler epoch, so the tiny topo-induced
			 * difference in T_mid is second order). Keeps the long-baseline
			 * (>1000 m) spline range-shift branch functional under -orbit. */
			if (orbitflag)
				orbit_exact_drho(&ox, Sm, Vm, ts_line, xdim, range, shft, drho0);
			else
			calc_drho(xdim, range, shft, avet, p1.RE, height, B, alpha, Bx, drho0);

			for (k = 0; k < xdim; k++) {
				shft[k] = (drho0[k] - drho[k]) / drange;
				real[k] = intfp[k].r;
				imag[k] = intfp[k].i;
			}
			/* shift the real part */
			spline_(&istart, &xdim, xs, real, ss, as);
			for (k = 0; k < xdim; k++) {
				ys = xs[k] + shft[k];
				evals_(&istart, &ys, &xdim, xs, real, ss, &test);
				intfp[k].r = (float)test;
			}
			/* shift imaginary part  */
			spline_(&istart, &xdim, xs, imag, ss, as);
			for (k = 0; k < xdim; k++) {
				ys = xs[k] + shft[k];
				evals_(&istart, &ys, &xdim, xs, imag, ss, &test); /* [F2] was 'real' (copy-paste bug) */
				intfp[k].i = (float)test;
			}
		}

		/* make interferogram */
		left_node = GMT_Get_Index(API, RE->header, j, 0);

		for (k = 0; k < xdim; k++) {

			//
			// iptr2[k].r = 1.0;
			// iptr2[k].i = 1.0;
			//

			iptr2[k] = Conjg(iptr2[k]);
			intfp[k] = Cmul(intfp[k], iptr2[k]);
			RE->data[left_node + k] = intfp[k].r;
			IM->data[left_node + k] = intfp[k].i;
		}
	}

	if (GMT_Write_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_ALL, NULL, real_filename, RE)) {
		die("Failed to update real.grd grid header", real_filename);
	}
	if (GMT_Write_Data(API, GMT_IS_GRID, GMT_IS_FILE, GMT_IS_SURFACE, GMT_GRID_ALL, NULL, imag_filename, IM)) {
		die("Failed to update imag.grd grid header", imag_filename);
	}

	if (GMT_Destroy_Session(API))
		return EXIT_FAILURE; /* Remove the GMT machinery */

	return (EXIT_SUCCESS);
}
