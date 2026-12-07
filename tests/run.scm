;; Tests for the rbf egg.  Run with chicken-install -test, or with
;; csi -s run.scm from this directory once the egg is installed.

(import scheme (chicken base) (chicken condition) (chicken format) srfi-1 srfi-4 test rbf)

;; Checks that ACTUAL is within the absolute tolerance TOL of EXPECTED.
;; The test name records both values, so a failure shows the residual.
(define (test-near name expected actual tol)
  (test-assert (sprintf "~A: expected ~A, got ~A" name expected actual)
               (<= (abs (- expected actual)) tol)))

(test-begin "rbf")

;; One-dimensional inverse multiquadric interpolant of y = 0.3 x^2 on
;; the integers 0..300, evaluated at three of the training points.
(test-group "imq 1-D quadratic"
  (let* ((xpoints (list-tabulate 301 (lambda (x) x)))
         (ypoints (map (lambda (x) (* 0.3 x x)) xpoints))
         (ip (make-interpolant 'imq 1 1.
                               (list->f64vector xpoints)
                               (list->f64vector ypoints))))
    (for-each (lambda (x y)
                (test-near (sprintf "x = ~A" x)
                           y
                           (f64vector-ref (eval-interpolant ip (f64vector x)) 0)
                           1e-4))
              '(1 51 101)
              '(0.3 780.3 3060.3))))

;; Reproduction tests.  For each basis, build an interpolant on a
;; small two-dimensional point set and evaluate it at the training
;; points.  An interpolant must return the training values there.
;;
;; The points form a 4 x 4 grid of unit spacing with a small
;; deterministic offset, so that no two pairwise distances coincide.
;; The training values come from a smooth test function.

(define repro-dim 2)

(define repro-points
  (append-map
   (lambda (i)
     (append-map
      (lambda (j)
        (list (+ i (* 0.1 (sin (+ i (* 2 j)))))
              (+ j (* 0.1 (cos (+ (* 3 i) j))))))
      (iota 4)))
   (iota 4)))

(define (repro-function x y)
  (+ (sin x) (* 0.5 (cos y)) (* 0.1 x y)))

(define repro-values
  (let recur ((ps repro-points) (ax '()))
    (if (null? ps)
        (reverse ax)
        (recur (cddr ps) (cons (repro-function (car ps) (cadr ps)) ax)))))

(define (test-reproduction basis scale)
  (let* ((xd (list->f64vector repro-points))
         (fd (list->f64vector repro-values))
         (ip (make-interpolant basis repro-dim scale xd fd))
         (fi (eval-interpolant ip xd)))
    (test (sprintf "~A: one value per training point" basis)
          (f64vector-length fd)
          (f64vector-length fi))
    (let loop ((k 0))
      (if (< k (f64vector-length fd))
          (begin
            (test-near (sprintf "~A: training point ~A" basis k)
                       (f64vector-ref fd k)
                       (f64vector-ref fi k)
                       1e-8)
            (loop (+ k 1)))))))

(test-group "reproduction at training points"
  (test-group "multiquadric (mq)" (test-reproduction 'mq 1.0))
  (test-group "inverse multiquadric (imq)" (test-reproduction 'imq 1.0))
  (test-group "thin-plate (tp)" (test-reproduction 'tp 1.0))
  (test-group "gaussian (ga)" (test-reproduction 'ga 1.0)))

(test-group "unknown basis"
  (test-error "make-interpolant signals an error"
              (make-interpolant 'no-such-basis 1 1.
                                (f64vector 0. 1.) (f64vector 0. 1.))))

;; A Gaussian basis whose scale is large compared with the point
;; spacing gives a nearly singular matrix whose SVD does not converge.
;; make-interpolant must signal an (exn rbf) condition carrying the
;; DSVDC error flag, and the process must keep running.
(test-group "SVD failure"
  (let ((xd (list->f64vector (list-tabulate 60 exact->inexact)))
        (fd (list->f64vector (list-tabulate 60 (lambda (j) (sin (/ j 3.)))))))
    (test "signals (exn rbf) with a positive DSVDC error flag"
          #t
          (condition-case (begin (make-interpolant 'ga 1 4. xd fd) #f)
            (e (exn rbf) (positive? (get-condition-property e 'rbf 'info)))))))

(load "gagrid.scm")

(test-end "rbf")

(test-exit)
