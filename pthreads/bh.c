/* bh.c (Pthreads) -- quadtree και Barnes-Hut, παράλληλα.
 *
 * Ίδιος αλγόριθμος με το serial/bh.c. Οι αλλαγές (ψάξε "Pthreads" παρακάτω):
 *   - bh_build:  το πλαίσιο και η αντιγραφή των σημείων με par_for.
 *                Το δέντρο: τα ΠΑΝΩ επίπεδα (μέχρι βάθος D) χτίζονται σειριακά
 *                από το build_top, και κάθε κελί στο βάθος D γίνεται μια "δουλειά"
 *                (job). Οι δουλειές (ανεξάρτητα υποδέντρα, σε ξένα κομμάτια του
 *                pts) χτίζονται παράλληλα με par_for. Με D ώστε 4^D >= 8p,
 *                υπάρχουν αρκετές δουλειές για να μοιραστούν ομοιόμορφα.
 *   - bh_centers: πρώτα τα υποδέντρα των δουλειών παράλληλα, μετά τα πάνω
 *                επίπεδα σειριακά (χρειάζονται τα κέντρα των παιδιών).
 *   - bh_repulsion: τα σημεία με par_for, κάθε νήμα με δικό του μερικό Z.
 *
 * --- Η περιγραφή του σειριακού: ---
 *
 * Τρία μέρη:
 *   1. ΧΤΙΣΙΜΟ (bh_build, build, split): χωρίζουμε το τετράγωνο που περιέχει
 *      όλα τα σημεία σε 4, ξανά σε 4, ..., μέχρι κάθε κελί να έχει <= m σημεία.
 *   2. ΚΕΝΤΡΑ ΜΑΖΑΣ (bh_centers, centers): ο μέσος όρος των σημείων κάθε κελιού.
 *   3. WALK (bh_repulsion, walk): για κάθε σημείο, ένα μακρινό κελί μετράει
 *      σαν ΕΝΑ σημείο στο κέντρο του (με βάρος count). Κοντινά κελιά ανοίγουν.
 */
#include "bh.h"
#include <math.h>     /* sqrt, fmax */
#include <stdlib.h>   /* malloc, calloc, free */
#include "par.h"      /* par_for, par_threads */

#define MAX_DEPTH 50  /* όριο βάθους: σημεία ΣΤΗΝ ΙΔΙΑ ΘΕΣΗ δεν χωρίζονται ποτέ,
                         οπότε χωρίς όριο η αναδρομή δεν θα τελείωνε */

/* ---------------------------------------------------------------------------
 * Ένα κελί του δέντρου = ένα τετράγωνο του επιπέδου.
 * ------------------------------------------------------------------------- */
typedef struct Node {
  double x0, y0, size;     /* κάτω αριστερή γωνία και πλευρά του τετραγώνου */
  int64_t count;           /* πόσα σημεία έχει μέσα */
  double cx, cy;           /* κέντρο μάζας (το γεμίζει το bh_centers) */
  int64_t lo, hi;          /* τα σημεία του κελιού είναι τα t->pts[lo..hi) */
  int is_leaf;             /* 1 = φύλλο: δεν χωρίζεται άλλο */
  struct Node *child[4];   /* τα 4 τεταρτημόρια, NULL αν κάποιο είναι άδειο.
                              Αρίθμηση: 0 κάτω-αριστ., 1 κάτω-δεξιά,
                                        2 πάνω-αριστ., 3 πάνω-δεξιά */
} Node;

/* Το δέντρο συνολικά. */
/* Pthreads: ένα υποδέντρο που θα χτιστεί από κάποιο νήμα. */
typedef struct {
  struct Node **slot;      /* πού θα γραφτεί η ρίζα του (node->child[q] του γονιού) */
  int64_t lo, hi;
  double x0, y0, size;
  int depth;
} Job;

struct Tree {
  int64_t n;               /* πλήθος σημείων */
  double *pts;             /* ΑΝΤΙΓΡΑΦΟ των σημείων (x, y, x, y, ...), σε νέα σειρά:
                              τα σημεία κάθε κελιού είναι το ένα μετά το άλλο */
  int64_t *ord;            /* ord[p] = ο ΑΡΧΙΚΟΣ αριθμός του σημείου στη θέση p.
                              Χρειάζεται για να ξέρουμε ποιο σημείο είναι ποιο
                              μετά την αναδιάταξη (π.χ. για να μη σπρώξει ένα
                              σημείο τον εαυτό του). */
  Node *root;              /* η ρίζα = το τετράγωνο που περιέχει όλα τα σημεία */
  int m;                   /* μέγεθος φύλλου */
  int D;                   /* Pthreads: βάθος όπου τα κελιά γίνονται δουλειές */
  Job *jobs;               /* Pthreads: οι δουλειές (υποδέντρα) */
  int64_t njobs, capjobs;
};

/* ===========================================================================
 * ΜΕΡΟΣ 1: ΧΤΙΣΙΜΟ
 * ========================================================================= */

/* Ανταλλάσσει τα σημεία στις θέσεις i και j: και τις συντεταγμένες (pts)
 * ΚΑΙ τον αρχικό αριθμό τους (ord), ώστε να μη χαθεί η ταυτότητά τους. */
static void swap_points(Tree *t, int64_t i, int64_t j) {
  double tx = t->pts[2*i], ty = t->pts[2*i + 1];
  int64_t to = t->ord[i];
  t->pts[2*i] = t->pts[2*j];  t->pts[2*i + 1] = t->pts[2*j + 1];  t->ord[i] = t->ord[j];
  t->pts[2*j] = tx;           t->pts[2*j + 1] = ty;               t->ord[j] = to;
}

/* Χώρισμα (όπως το partition του quicksort).
 * Στο διάστημα [lo, hi) βάζει ΜΠΡΟΣΤΑ τα σημεία με συντεταγμένη < mid
 * και ΠΙΣΩ τα υπόλοιπα. axis: 0 = κοιτάμε το x, 1 = κοιτάμε το y.
 * Επιστρέφει τη θέση όπου αρχίζουν τα "μεγάλα". */
static int64_t split(Tree *t, int64_t lo, int64_t hi, int axis, double mid) {
  int64_t i = lo, j = hi - 1;
  while (i <= j) {
    if (t->pts[2*i + axis] < mid) i++;   /* σωστή πλευρά: προχώρα */
    else swap_points(t, i, j--);         /* λάθος πλευρά: στείλ' το στο τέλος */
  }
  return i;
}

/* Χτίζει (αναδρομικά) το κελί για τα σημεία [lo, hi), με κάτω αριστερή γωνία
 * (x0, y0) και πλευρά size. depth = πόσο βαθιά είμαστε, m = μέγεθος φύλλου.
 * Μόνο η δομή: τα κέντρα μάζας τα υπολογίζει αργότερα το centers(). */
static Node *build(Tree *t, int64_t lo, int64_t hi, double x0, double y0, double size,
                   int depth, int m) {
  Node *node = calloc(1, sizeof *node);   /* νέο κελί, όλα τα πεδία = 0 / NULL */
  node->x0 = x0;  node->y0 = y0;  node->size = size;
  node->lo = lo;  node->hi = hi;  node->count = hi - lo;

  /* (Α) Λίγα σημεία (ή πολύ βαθιά): φύλλο, τέλος. */
  if (node->count <= m || depth >= MAX_DEPTH) {
    node->is_leaf = 1;
    return node;
  }

  /* (Β) Χωρίζουμε τα σημεία στα 4 τεταρτημόρια με τρία split. */
  double half = size / 2;
  int64_t a = split(t, lo, hi, 1, y0 + half);     /* κατά y: [lo,a) κάτω, [a,hi) πάνω */
  int64_t b = split(t, lo, a, 0, x0 + half);      /* κάτω κατά x: [lo,b) αριστ., [b,a) δεξιά */
  int64_t c = split(t, a, hi, 0, x0 + half);      /* πάνω κατά x: [a,c) αριστ., [c,hi) δεξιά */
  int64_t from[4] = { lo, b, a, c };              /* αρχή κάθε τεταρτημορίου */
  int64_t to[4]   = { b,  a, c, hi };             /* τέλος κάθε τεταρτημορίου */

  /* (Γ) Ένα παιδί για κάθε μη άδειο τεταρτημόριο.
   *     (q & 1) = 1 αν είναι δεξιά  -> η γωνία μετακινείται κατά half στο x
   *     (q >> 1) = 1 αν είναι πάνω  -> η γωνία μετακινείται κατά half στο y */
  for (int q = 0; q < 4; q++) {
    if (to[q] == from[q]) continue;               /* άδειο: κανένα παιδί */
    node->child[q] = build(t, from[q], to[q],
                           x0 + (q & 1) * half, y0 + (q >> 1) * half,
                           half, depth + 1, m);   /* αναδρομή, μισή πλευρά */
  }
  return node;
}

/* Pthreads: σαν το build, αλλά τα παιδιά στο βάθος D δεν χτίζονται εδώ:
 * γράφονται ως δουλειές, για να τα χτίσουν τα νήματα μετά. */
static Node *build_top(Tree *t, int64_t lo, int64_t hi, double x0, double y0, double size,
                       int depth) {
  Node *node = calloc(1, sizeof *node);
  node->x0 = x0;  node->y0 = y0;  node->size = size;
  node->lo = lo;  node->hi = hi;  node->count = hi - lo;

  if (node->count <= t->m || depth >= MAX_DEPTH) {
    node->is_leaf = 1;
    return node;
  }

  double half = size / 2;
  int64_t a = split(t, lo, hi, 1, y0 + half);
  int64_t b = split(t, lo, a, 0, x0 + half);
  int64_t c = split(t, a, hi, 0, x0 + half);
  int64_t from[4] = { lo, b, a, c };
  int64_t to[4]   = { b,  a, c, hi };

  for (int q = 0; q < 4; q++) {
    if (to[q] == from[q]) continue;
    double cx0 = x0 + (q & 1) * half, cy0 = y0 + (q >> 1) * half;
    if (depth + 1 >= t->D) {                       /* βάθος D: γίνεται δουλειά */
      if (t->njobs == t->capjobs) {
        t->capjobs = t->capjobs ? 2 * t->capjobs : 64;
        t->jobs = realloc(t->jobs, t->capjobs * sizeof *t->jobs);
      }
      t->jobs[t->njobs++] = (Job){ &node->child[q], from[q], to[q], cx0, cy0, half, depth + 1 };
    } else {
      node->child[q] = build_top(t, from[q], to[q], cx0, cy0, half, depth + 1);
    }
  }
  return node;
}

/* Pthreads: κάθε νήμα χτίζει όποιες δουλειές του πέσουν. Τα υποδέντρα
 * πειράζουν ξένα κομμάτια του pts/ord, άρα δεν συγκρούονται. */
static void jobs_build_body(int64_t lo, int64_t hi, int tid, void *p) {
  (void)tid;
  Tree *t = p;
  for (int64_t k = lo; k < hi; k++) {
    Job *j = &t->jobs[k];
    *j->slot = build(t, j->lo, j->hi, j->x0, j->y0, j->size, j->depth, t->m);
  }
}

/* Pthreads: πλαίσιο + αντιγραφή, κάθε νήμα με δικά του min/max. */
typedef struct { Tree *t; const double *Y; double *mm; } box_arg;   /* mm[4*tid..] */

static void box_body(int64_t lo, int64_t hi, int tid, void *p) {
  box_arg *a = p;
  double *mm = a->mm + 4 * tid;            /* minx, maxx, miny, maxy του νήματος */
  for (int64_t i = lo; i < hi; i++) {
    double x = a->Y[2*i], y = a->Y[2*i + 1];
    a->t->pts[2*i] = x;  a->t->pts[2*i + 1] = y;  a->t->ord[i] = i;
    if (x < mm[0]) mm[0] = x;
    if (x > mm[1]) mm[1] = x;
    if (y < mm[2]) mm[2] = y;
    if (y > mm[3]) mm[3] = y;
  }
}

Tree *bh_build(int64_t n, const double *Y, int leaf_capacity) {
  if (leaf_capacity < 1) leaf_capacity = 1;

  Tree *t = calloc(1, sizeof *t);
  t->n   = n;
  t->m   = leaf_capacity;
  t->pts = malloc(2 * n * sizeof *t->pts);
  t->ord = malloc(n * sizeof *t->ord);

  /* Pthreads: πλαίσιο και αντιγραφή παράλληλα. Κάθε νήμα ξεκινά από το
   * σημείο 0 (ασφαλής αρχική τιμή) και κρατά δικά του min/max. */
  int p = par_threads();
  double *mm = malloc(4 * p * sizeof *mm);
  for (int k = 0; k < p; k++) {
    mm[4*k] = mm[4*k + 1] = Y[0];
    mm[4*k + 2] = mm[4*k + 3] = Y[1];
  }
  box_arg ba = { t, Y, mm };
  par_for(n, 16384, box_body, &ba);
  double minx = mm[0], maxx = mm[1], miny = mm[2], maxy = mm[3];
  for (int k = 1; k < p; k++) {                  /* ένωση των αποτελεσμάτων */
    if (mm[4*k]     < minx) minx = mm[4*k];
    if (mm[4*k + 1] > maxx) maxx = mm[4*k + 1];
    if (mm[4*k + 2] < miny) miny = mm[4*k + 2];
    if (mm[4*k + 3] > maxy) maxy = mm[4*k + 3];
  }
  free(mm);

  double span = fmax(maxx - minx, maxy - miny) * 1.0001 + 1e-12;

  /* Pthreads: βάθος D ώστε 4^D >= 8p (π.χ. p = 4 -> D = 3, έως 64 δουλειές). */
  t->D = 1;
  while ((1LL << (2 * t->D)) < 8LL * p) t->D++;

  t->root = build_top(t, 0, n, minx, miny, span, 0);   /* πάνω επίπεδα, σειριακά */
  par_for(t->njobs, 1, jobs_build_body, t);            /* υποδέντρα, παράλληλα */
  return t;
}

/* ===========================================================================
 * ΜΕΡΟΣ 2: ΚΕΝΤΡΑ ΜΑΖΑΣ
 * ========================================================================= */

/* Από τα φύλλα προς τη ρίζα (πρώτα τα παιδιά, μετά ο εαυτός μας).
 * Φύλλο:      μέσος όρος των σημείων του.
 * Εσωτερικό:  μέσος όρος των κέντρων των παιδιών, το καθένα επί το πλήθος
 *             του (ένα παιδί με 100 σημεία μετράει 100 φορές περισσότερο). */
static void centers(Tree *t, Node *node) {
  double sx = 0, sy = 0;
  if (node->is_leaf) {
    for (int64_t p = node->lo; p < node->hi; p++) {
      sx += t->pts[2*p];
      sy += t->pts[2*p + 1];
    }
  } else {
    for (int c = 0; c < 4; c++) {
      Node *ch = node->child[c];
      if (!ch) continue;
      centers(t, ch);                 /* αναδρομή: πρώτα το παιδί */
      sx += ch->count * ch->cx;
      sy += ch->count * ch->cy;
    }
  }
  /* Αποθηκεύουμε το κέντρο ΕΤΟΙΜΟ, ώστε το walk να μη διαιρεί σε κάθε
   * επίσκεψη (αυτό έκανε το walk 10-17% ταχύτερο). */
  node->cx = sx / node->count;
  node->cy = sy / node->count;
}

/* Pthreads: τα πάνω επίπεδα (βάθος < D). Τα κελιά στο βάθος D είναι ρίζες
 * δουλειών, και τα κέντρα τους έχουν ήδη υπολογιστεί παράλληλα. */
static void centers_top(Tree *t, Node *node, int depth) {
  if (depth >= t->D) return;                 /* ρίζα δουλειάς: έτοιμο */
  double sx = 0, sy = 0;
  if (node->is_leaf) {
    for (int64_t p = node->lo; p < node->hi; p++) {
      sx += t->pts[2*p];
      sy += t->pts[2*p + 1];
    }
  } else {
    for (int c = 0; c < 4; c++) {
      Node *ch = node->child[c];
      if (!ch) continue;
      centers_top(t, ch, depth + 1);
      sx += ch->count * ch->cx;
      sy += ch->count * ch->cy;
    }
  }
  node->cx = sx / node->count;
  node->cy = sy / node->count;
}

static void jobs_centers_body(int64_t lo, int64_t hi, int tid, void *p) {
  (void)tid;
  Tree *t = p;
  for (int64_t k = lo; k < hi; k++) centers(t, *t->jobs[k].slot);
}

void bh_centers(Tree *t) {
  par_for(t->njobs, 1, jobs_centers_body, t);   /* 1. υποδέντρα, παράλληλα */
  centers_top(t, t->root, 0);                   /* 2. πάνω επίπεδα, σειριακά */
}

/* ===========================================================================
 * ΜΕΡΟΣ 3: WALK (η άπωση)
 * ========================================================================= */

/* Για το σημείο i, που είναι στη θέση (x, y), προσθέτει:
 *   στο (fx, fy) την άπωση, Σ w^2 (y_i - y_j), ΧΩΡΙΣ διαίρεση με Z,
 *   στο Zsum τη συνεισφορά στο Z,           Σ w,
 * με w = 1 / (1 + d^2), από όλα τα σημεία μέσα στο κελί node. */
static void walk(const Tree *t, const Node *node, int64_t i, double x, double y,
                 double theta, double *fx, double *fy, double *Zsum) {
  /* (1) Απόσταση (στο τετράγωνο) από το κέντρο μάζας του κελιού. */
  double dx = x - node->cx;
  double dy = y - node->cy;
  double d2 = dx*dx + dy*dy;

  /* (2) Κριτήριο της εκφώνησης:  διαγώνιος / απόσταση < θ
   *     γραμμένο χωρίς διαίρεση:  διαγώνιος < θ * απόσταση.
   *     Η εκφώνηση ζητάει ΔΙΑΓΩΝΙΟ (όχι πλευρά: η πλευρά δίνει διπλάσιο σφάλμα).
   *     Για θ < 1, ένα κελί που ΠΕΡΙΕΧΕΙ το i δεν γίνεται ποτέ δεκτό
   *     (η απόσταση του i από το κέντρο είναι μικρότερη από τη διαγώνιο). */
  double diagonal = node->size * sqrt(2.0);
  if (diagonal < theta * sqrt(d2)) {
    /* (3) ΔΕΚΤΟ: όλα τα count σημεία σαν ένα, στο κέντρο του κελιού. */
    double w = 1.0 / (1.0 + d2);
    *Zsum += node->count * w;
    *fx   += node->count * w * w * dx;
    *fy   += node->count * w * w * dy;
    return;
  }

  if (node->is_leaf) {
    /* (4) Κοντινό φύλλο: τα σημεία του ΕΝΑ-ΕΝΑ, ακριβώς. */
    for (int64_t p = node->lo; p < node->hi; p++) {
      if (t->ord[p] == i) continue;   /* ο εαυτός του: παράλειψη (με βάση τον
                                         ΔΕΙΚΤΗ, ώστε άλλα σημεία στην ίδια
                                         θέση να μετρούν κανονικά) */
      double ex = x - t->pts[2*p];
      double ey = y - t->pts[2*p + 1];
      double w  = 1.0 / (1.0 + ex*ex + ey*ey);
      *Zsum += w;
      *fx   += w * w * ex;
      *fy   += w * w * ey;
    }
    return;
  }

  /* (5) Κοντινό εσωτερικό κελί: ΑΝΟΙΞΕ το, ρώτα το ίδιο τα παιδιά του. */
  for (int c = 0; c < 4; c++)
    if (node->child[c]) walk(t, node->child[c], i, x, y, theta, fx, fy, Zsum);
}

/* Pthreads: το σώμα του βρόχου των σημείων. */
typedef struct { const Tree *t; const double *Y; double theta; double *Frep; double *Zpart; } rep_arg;

static void rep_body(int64_t lo, int64_t hi, int tid, void *p) {
  rep_arg *a = p;
  double zlocal = 0;                              /* μερικό Z αυτού του κομματιού */
  for (int64_t i = lo; i < hi; i++) {
    double zi = 0, fx = 0, fy = 0;
    walk(a->t, a->t->root, i, a->Y[2*i], a->Y[2*i + 1], a->theta, &fx, &fy, &zi);
    a->Frep[2*i]     = fx;                        /* ακόμα ΧΩΡΙΣ /Z */
    a->Frep[2*i + 1] = fy;
    zlocal += zi;
  }
  a->Zpart[tid] += zlocal;                        /* μόνο το δικό του νήμα γράφει εδώ */
}

typedef struct { double *Frep; double Z; } div_arg;

static void div_body(int64_t lo, int64_t hi, int tid, void *p) {
  (void)tid;
  div_arg *a = p;
  for (int64_t k = lo; k < hi; k++) a->Frep[k] /= a->Z;
}

double bh_repulsion(const Tree *t, const double *Y, double theta, double *Frep) {
  int64_t n = t->n;
  int p = par_threads();

  /* Κάθε νήμα αθροίζει στο ΔΙΚΟ ΤΟΥ Zpart[tid] (όπως το reduction του OpenMP).
   * Αν όλα έγραφαν σε ένα κοινό Z, προσθέσεις θα χάνονταν (data race). */
  double *Zpart = calloc(p, sizeof *Zpart);
  rep_arg a = { t, Y, theta, Frep, Zpart };
  par_for(n, 256, rep_body, &a);                  /* δυναμικά: σημεία σε πυκνές
                                                     περιοχές κοστίζουν περισσότερο */
  double Z = 0;
  for (int k = 0; k < p; k++) Z += Zpart[k];      /* τώρα ξέρουμε το τελικό Z */
  free(Zpart);

  div_arg d = { Frep, Z };
  par_for(2 * n, 16384, div_body, &d);
  return Z;
}

/* ===========================================================================
 * Ελευθέρωση μνήμης
 * ========================================================================= */

static void free_node(Node *node) {
  if (!node) return;
  for (int c = 0; c < 4; c++) free_node(node->child[c]);   /* πρώτα τα παιδιά */
  free(node);
}

void bh_free(Tree *t) {
  free(t->jobs);
  free_node(t->root);
  free(t->pts);
  free(t->ord);
  free(t);
}
