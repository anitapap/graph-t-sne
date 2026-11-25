/* bh.c (OpenMP) -- quadtree και Barnes-Hut, παράλληλα.
 *
 * Ίδιος αλγόριθμος με το serial/bh.c. Οι αλλαγές (ψάξε "OpenMP" παρακάτω):
 *   - bh_build:     το πλαίσιο των σημείων με reduction(min/max),
 *                   και τα 4 παιδιά κάθε μεγάλου κελιού χτίζονται ως ΔΙΑΦΟΡΕΤΙΚΑ
 *                   tasks (δουλεύουν σε ξένα κομμάτια του pts, άρα χωρίς σύγκρουση),
 *   - bh_centers:   τα παιδιά ως tasks, και taskwait πριν τα συνδυάσουμε,
 *   - bh_repulsion: τα σημεία μοιράζονται στα νήματα (κάθε walk είναι ανεξάρτητο),
 *                   το Z αθροίζεται με reduction(+:Z).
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
 
#define TASK_CUTOFF 4096  /* OpenMP: κελιά με λιγότερα σημεία χτίζονται χωρίς νέο
                            task. Ένα task για λίγα σημεία κοστίζει περισσότερο
                            (δημιουργία, χρονοδρομολόγηση) από τη δουλειά του. */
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
struct Tree {
  int64_t n;               /* πλήθος σημείων */
  double *pts;             /* ΑΝΤΙΓΡΑΦΟ των σημείων (x, y, x, y, ...), σε νέα σειρά:
                              τα σημεία κάθε κελιού είναι το ένα μετά το άλλο */
  int64_t *ord;            /* ord[p] = ο ΑΡΧΙΚΟΣ αριθμός του σημείου στη θέση p.
                              Χρειάζεται για να ξέρουμε ποιο σημείο είναι ποιο
                              μετά την αναδιάταξη (π.χ. για να μη σπρώξει ένα
                              σημείο τον εαυτό του). */
  Node *root;              /* η ρίζα = το τετράγωνο που περιέχει όλα τα σημεία */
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
    if (to[q] - from[q] > TASK_CUTOFF) {
      /* OpenMP: μεγάλο παιδί -> νέο task. Κάποιο ελεύθερο νήμα θα το πάρει.
       * Ασφαλές: κάθε παιδί πειράζει μόνο τα pts[from[q]..to[q]), που δεν
       * επικαλύπτονται, και γράφει μόνο το δικό του node->child[q]. */
      #pragma omp task firstprivate(q)
      node->child[q] = build(t, from[q], to[q],
                             x0 + (q & 1) * half, y0 + (q >> 1) * half,
                             half, depth + 1, m);
    } else {
      node->child[q] = build(t, from[q], to[q],
                             x0 + (q & 1) * half, y0 + (q >> 1) * half,
                             half, depth + 1, m);   /* αναδρομή, μισή πλευρά */
    }
  }
  #pragma omp taskwait   /* OpenMP: περίμενε τα παιδιά πριν επιστρέψεις */
  return node;
}
 
Tree *bh_build(int64_t n, const double *Y, int leaf_capacity) {
  if (leaf_capacity < 1) leaf_capacity = 1;
 
  Tree *t = malloc(sizeof *t);
  t->n   = n;
  t->pts = malloc(2 * n * sizeof *t->pts);
  t->ord = malloc(n * sizeof *t->ord);
 
  /* Αντιγράφουμε τα σημεία (το αρχικό Y δεν αλλάζει ποτέ), ord[i] = i,
   * και βρίσκουμε το μικρότερο ορθογώνιο που τα περιέχει όλα. */
  double minx = Y[0], maxx = Y[0], miny = Y[1], maxy = Y[1];
  /* OpenMP: κάθε νήμα βρίσκει min/max στο κομμάτι του, το reduction τα ενώνει. */
  #pragma omp parallel for reduction(min:minx, miny) reduction(max:maxx, maxy)
  for (int64_t i = 0; i < n; i++) {
    double x = Y[2*i], y = Y[2*i + 1];
    t->pts[2*i] = x;  t->pts[2*i + 1] = y;  t->ord[i] = i;
    if (x < minx) minx = x;
    if (x > maxx) maxx = x;
    if (y < miny) miny = y;
    if (y > maxy) maxy = y;
  }
 
  /* Τετράγωνο με πλευρά τη μεγαλύτερη διάσταση.
   * *1.0001: λίγο μεγαλύτερο, ώστε το σημείο με το μέγιστο x (ή y) να είναι
   *          ΜΕΣΑ και όχι πάνω στο όριο.
   * +1e-12:  αν όλα τα σημεία είναι στην ίδια θέση, η πλευρά να μην είναι 0. */
  double span = fmax(maxx - minx, maxy - miny) * 1.0001 + 1e-12;
 
  /* OpenMP: φτιάχνουμε την ομάδα νημάτων ΜΙΑ φορά (parallel). Ένα νήμα
   * (single) ξεκινάει την αναδρομή και τα υπόλοιπα παίρνουν τα tasks της. */
  #pragma omp parallel
  #pragma omp single
  t->root = build(t, 0, n, minx, miny, span, 0, leaf_capacity);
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
      if (ch->count > TASK_CUTOFF) {
        #pragma omp task firstprivate(ch)   /* OpenMP: μεγάλο παιδί -> task */
        centers(t, ch);
      } else {
        centers(t, ch);               /* αναδρομή: πρώτα το παιδί */
      }
    }
    #pragma omp taskwait              /* OpenMP: τα κέντρα των παιδιών πρέπει να
                                         είναι ΕΤΟΙΜΑ πριν τα χρησιμοποιήσουμε */
    for (int c = 0; c < 4; c++) {
      Node *ch = node->child[c];
      if (!ch) continue;
      sx += ch->count * ch->cx;
      sy += ch->count * ch->cy;
    }
  }
  /* Αποθηκεύουμε το κέντρο ΕΤΟΙΜΟ, ώστε το walk να μη διαιρεί σε κάθε
   * επίσκεψη (αυτό έκανε το walk 10-17% ταχύτερο). */
  node->cx = sx / node->count;
  node->cy = sy / node->count;
}
 
void bh_centers(Tree *t) {
  #pragma omp parallel
  #pragma omp single
  centers(t, t->root);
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
 
double bh_repulsion(const Tree *t, const double *Y, double theta, double *Frep) {
  int64_t n = t->n;
  double Z = 0;
  /* OpenMP: κάθε σημείο κάνει το δικό του walk και γράφει μόνο στο δικό του
   * Frep[2i]. Το δέντρο μόνο το ΔΙΑΒΑΖΟΥΜΕ. Το μόνο κοινό είναι το Z:
   * reduction(+:Z) δίνει σε κάθε νήμα δικό του μερικό Z και στο τέλος τα αθροίζει.
   * dynamic: σημεία σε πυκνές περιοχές ανοίγουν πολύ περισσότερα κελιά. */
  #pragma omp parallel for schedule(dynamic, 256) reduction(+:Z)
  for (int64_t i = 0; i < n; i++) {               /* για κάθε σημείο */
    double zi = 0, fx = 0, fy = 0;
    walk(t, t->root, i, Y[2*i], Y[2*i + 1], theta, &fx, &fy, &zi);  /* από τη ρίζα */
    Frep[2*i]     = fx;                           /* ακόμα ΧΩΡΙΣ /Z */
    Frep[2*i + 1] = fy;
    Z += zi;                                      /* το Z από όλα τα σημεία */
  }
  /* Μόνο ΤΩΡΑ ξέρουμε το τελικό Z (είναι άθροισμα πάνω σε ΟΛΑ τα σημεία),
   * οπότε μόνο τώρα μπορούμε να διαιρέσουμε. */
  #pragma omp parallel for
  for (int64_t k = 0; k < 2 * n; k++) Frep[k] /= Z;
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
  free_node(t->root);
  free(t->pts);
  free(t->ord);
  free(t);
}
 