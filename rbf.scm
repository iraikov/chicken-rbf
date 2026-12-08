
;;; Scheme bindings to  Multidimensional Interpolation with Radial Basis Functions 
;;; by John Burkardt 
;;;
;;; This program is free software: you can redistribute it and/or modify
;;; it under the terms of the GNU General Public License as published by
;;; the Free Software Foundation, either version 3 of the License, or
;;; (at your option) any later version.

;;; This program is distributed in the hope that it will be useful,
;;; but WITHOUT ANY WARRANTY; without even the implied warranty of
;;; MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
;;; GNU General Public License for more details.

;;; You should have received a copy of the GNU General Public License
;;; along with this program.  If not, see <http://www.gnu.org/licenses/>.

;;; -------------------------------------------------------------------------------

(module
 rbf
 
 (
  make-interpolant
  eval-interpolant
  )

  (import scheme (chicken base) (chicken condition) (chicken foreign) srfi-4)

  
  (define-record-type <RBFInterpolant>
    (make-RBFInterpolant rank basis scale npoints xpoints weights)
    RBFInterpolant?
    (rank  RBFInterpolant-rank)
    (basis RBFInterpolant-basis)
    (scale  RBFInterpolant-scale)
    (npoints RBFInterpolant-npoints)
    (xpoints RBFInterpolant-xpoints)
    (weights RBFInterpolant-weights))


  
  #>
  #include <rbf_interp_nd.hpp>
  
  <#

;; The basis callback, as declared in rbf_interp_nd.hpp:
;;
;;   typedef void rbf_basis_fn ( int n, double r[], double r0, double v[] );
;;
;; R and V are scratch arrays allocated by the C++ code with new[],
;; so the callback type uses (c-pointer double) and not f64vector.
;; Both foreign lambdas below use this one type.

  (define-foreign-type rbf-basis
    (function void (int (c-pointer double) double (c-pointer double))))

  (define cphi1 (foreign-value "phi1" rbf-basis))
  (define cphi2 (foreign-value "phi2" rbf-basis))
  (define cphi3 (foreign-value "phi3" rbf-basis))
  (define cphi4 (foreign-value "phi4" rbf-basis))

  (define (basis-pointer loc basis)
    (case basis
      ((mq multiquadratic) cphi1)
      ((imq inverse-multiquadratic) cphi2)
      ((tp thin-plate) cphi3)
      ((ga gaussian) cphi4)
      (else (error loc "unknown basis" basis))))

  
;;   Evaluates a radial basis function interpolant.
;;    Input, int M, the spatial dimension.
;;  
;;      Input, int ND, the number of data points.
;;  
;;      Input, double XD[M*ND], the data points.
;;  
;;      Input, double R0, a scale factor.  R0 should be larger than the typical
;;      separation between points, but smaller than the maximum separation.
;;      The value of R0 has a significant effect on the resulting interpolant.
;;  
;;      Input, void PHI ( int N, double R[], double R0, double V[] ), a 
;;      function to evaluate the radial basis functions.
;;  
;;      Input, double W[ND], the weights, as computed by RBF_WEIGHTS.
;;  
;;      Input, int NI, the number of interpolation points.
;;  
;;      Input, double XI[M*NI], the interpolation points.
;;  
;;      Output, double RBF_INTERP_ND[NI], the interpolated values.
;;  void rbf_interp_nd ( int m, int nd, double xd[], double r0, 
;;                       void phi ( int n, double r[], double r0, double v[] ), double w[], 
;;                       int ni, double xi[], double fi[] );
  (define crbf_interp_nd (foreign-lambda void "rbf_interp_nd"
                                         int int f64vector double
                                         rbf-basis
                                         f64vector int f64vector f64vector))

;;   Computes weights for radial basis function interpolation. 
;;      Input, int M, the spatial dimension.
;;  
;;      Input, int ND, the number of data points.
;;  
;;      Input, double XD[M*ND], the data points.
;;  
;;      Input, double R0, a scale factor.  R0 should be larger than the typical
;;      separation between points, but smaller than the maximum separation.
;;      The value of R0 has a significant effect on the resulting interpolant.
;;  
;;      Input, void PHI ( int N, double R[], double R0, double V[] ), a 
;;      function to evaluate the radial basis functions.
;;  
;;      Input, double FD[ND], the function values at the data points.
;;  
;;      Output, double W[ND], the weights.
;;  
;;      Output, int RBF_WEIGHT, zero on success, or the nonzero error flag
;;      of the LINPACK routine DSVDC when the SVD did not converge.
;;  int rbf_weight ( int m, int nd, double xd[], double r0, 
;;                   rbf_basis_fn *phi, double fd[], double w[] );

  (define crbf_weight (foreign-lambda int "rbf_weight"
                                      int int f64vector double
                                      rbf-basis
                                      f64vector f64vector))

  (define (make-interpolant basis m scale xpoints ypoints)
    (let ((npoints (quotient (f64vector-length xpoints) m)))
      (assert (= npoints (f64vector-length ypoints)))
      (let ((weights (make-f64vector npoints))
            (basis-ptr (basis-pointer 'make-interpolant basis)))
        (let ((info (crbf_weight m npoints xpoints scale basis-ptr ypoints weights)))
          (if (not (zero? info))
              (svd-error 'make-interpolant info basis scale)))
        (make-RBFInterpolant m basis scale npoints xpoints weights))
      ))

;; Signals that the SVD of the interpolation matrix did not converge.
;; The condition has kinds exn and rbf, so callers can catch it with
;; (condition-case ... ((exn rbf) ...)).  The rbf part carries the
;; DSVDC error flag as property info.  The usual cause is a nearly
;; singular matrix, for example a Gaussian basis whose scale is large
;; compared with the point spacing.
  (define (svd-error loc info basis scale)
    (abort
     (make-composite-condition
      (make-property-condition
       'exn
       'location loc
       'message "SVD of the interpolation matrix did not converge (DSVDC error flag, basis, scale)"
       'arguments (list info basis scale))
      (make-property-condition 'rbf 'info info))))

  
  (define (eval-interpolant interpolant ipoints)
    (let* (
           (m (RBFInterpolant-rank interpolant))
           (basis (RBFInterpolant-basis interpolant))
           (xpoints (RBFInterpolant-xpoints interpolant))
           (nd (RBFInterpolant-npoints interpolant))
           (scale (RBFInterpolant-scale interpolant))
           (weights (RBFInterpolant-weights interpolant))
           (ni (quotient (f64vector-length ipoints) m))
           (fpoints (make-f64vector ni))
           (basis-ptr (basis-pointer 'eval-interpolant basis))
           )
      (crbf_interp_nd m nd xpoints scale basis-ptr weights ni ipoints fpoints)
      fpoints))


  
  
  ) ; end of library

