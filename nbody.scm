;; ==========================================
;; N-Body System Simulator (极致性能修复版)
;; ==========================================
(import (chezscheme))

(optimize-level 3)

(define PI 3.141592653589793)
(define SOLAR_MASS (fl* 4.0 (fl* PI PI)))
(define DAYS_PER_YEAR 365.24)

;; 5个天体，每个天体7个双精度浮点数属性 (x, y, z, vx, vy, vz, mass)
(define NBODIES 5)
(define BODY_SIZE 7)

;; 属性在底层 flvector 中的偏移量
(define X  0) (define Y  1) (define Z  2)
(define VX 3) (define VY 4) (define VZ 5)
(define MASS 6)

;; 修复后的宏定义
(define-syntax get-val
  (syntax-rules ()
    ((_ bodies i offset)
     (flvector-ref bodies (fx+ (fx* i BODY_SIZE) offset)))))

(define-syntax set-val!
  (syntax-rules ()
    ((_ bodies i offset val)
     (flvector-set! bodies (fx+ (fx* i BODY_SIZE) offset) val))))

;; 初始化原始数据阵列
(define bodies-data
  (flvector
   ;; 0: Sun
   0.0 0.0 0.0 0.0 0.0 0.0 SOLAR_MASS
   ;; 1: Jupiter
   4.84143144246472090e+00 -1.16032004402742839e+00 -1.03622044471123109e-01 (fl* 1.66007664274403694e-03 DAYS_PER_YEAR) (fl* 7.69901118419740425e-03 DAYS_PER_YEAR) (fl* -6.90460016972063023e-05 DAYS_PER_YEAR) (fl* 9.54791938424326609e-04 SOLAR_MASS)
   ;; 2: Saturn
   8.34336671824457987e+00 4.12479856412430479e+00 -4.03523417114321381e-01 (fl* -2.76742510726862411e-03 DAYS_PER_YEAR) (fl* 4.99852801234917238e-03 DAYS_PER_YEAR) (fl* 2.30417297573763929e-05 DAYS_PER_YEAR) (fl* 2.85885980666130812e-04 SOLAR_MASS)
   ;; 3: Uranus
   1.28943695621391310e+01 -1.51111514016986312e+01 -2.23307578892655734e-01 (fl* 2.96460137564761618e-03 DAYS_PER_YEAR) (fl* 2.37847173959480950e-03 DAYS_PER_YEAR) (fl* -2.96589568540237556e-05 DAYS_PER_YEAR) (fl* 4.36624404335156298e-05 SOLAR_MASS)
   ;; 4: Neptune
   1.53796971148509165e+01 -2.59193146099879641e+01 1.79258772950371181e-01 (fl* 2.68067772490389322e-03 DAYS_PER_YEAR) (fl* 1.62824170038242295e-03 DAYS_PER_YEAR) (fl* -9.51592254519715870e-05 DAYS_PER_YEAR) (fl* 5.15138902046611451e-05 SOLAR_MASS)))

;; 动量校正
(define (offset-momentum! b)
  (let ([px 0.0] [py 0.0] [pz 0.0])
    (do ([i 0 (fx+ i 1)])
        ((fx= i NBODIES))
      (let ([m (get-val b i MASS)])
        (set! px (fl+ px (fl* (get-val b i VX) m)))
        (set! py (fl+ py (fl* (get-val b i VY) m)))
        (set! pz (fl+ pz (fl* (get-val b i VZ) m)))))
    (set-val! b 0 VX (fl/ (fl- 0.0 px) SOLAR_MASS))
    (set-val! b 0 VY (fl/ (fl- 0.0 py) SOLAR_MASS))
    (set-val! b 0 VZ (fl/ (fl- 0.0 pz) SOLAR_MASS))))

;; 物理演化核心函数
(define (advance! b dt)
  (do ([i 0 (fx+ i 1)])
      ((fx= i NBODIES))
    (let ([ix (get-val b i X)] [iy (get-val b i Y)] [iz (get-val b i Z)])
      (do ([j (fx+ i 1) (fx+ j 1)])
          ((fx= j NBODIES))
        (let* ([dx (fl- ix (get-val b j X))]
               [dy (fl- iy (get-val b j Y))]
               [dz (fl- iz (get-val b j Z))]
               [d-sq (fl+ (fl* dx dx) (fl+ (fl* dy dy) (fl* dz dz)))]
               [distance (flsqrt d-sq)]
               [mag (fl/ dt (fl* d-sq distance))]
               [i-mass (get-val b i MASS)]
               [j-mass (get-val b j MASS)])

          (set-val! b i VX (fl- (get-val b i VX) (fl* dx (fl* j-mass mag))))
          (set-val! b i VY (fl- (get-val b i VY) (fl* dy (fl* j-mass mag))))
          (set-val! b i VZ (fl- (get-val b i VZ) (fl* dz (fl* j-mass mag))))

          (set-val! b j VX (fl+ (get-val b j VX) (fl* dx (fl* i-mass mag))))
          (set-val! b j VY (fl+ (get-val b j VY) (fl* dy (fl* i-mass mag))))
          (set-val! b j VZ (fl+ (get-val b j VZ) (fl* dz (fl* i-mass mag))))))))

  ;; 同步更新位置
  (do ([i 0 (fx+ i 1)])
      ((fx= i NBODIES))
    (set-val! b i X (fl+ (get-val b i X) (fl* dt (get-val b i VX))))
    (set-val! b i Y (fl+ (get-val b i Y) (fl* dt (get-val b i VY))))
    (set-val! b i Z (fl+ (get-val b i Z) (fl* dt (get-val b i VZ))))))

;; 能量计算
(define (energy b)
  (let ([e 0.0])
    (do ([i 0 (fx+ i 1)])
        ((fx= i NBODIES) e)
      (let* ([ix (get-val b i X)] [iy (get-val b i Y)] [iz (get-val b i Z)]
             [vx (get-val b i VX)] [vy (get-val b i VY)] [vz (get-val b i VZ)]
             [v-sq (fl+ (fl* vx vx) (fl+ (fl* vy vy) (fl* vz vz)))])
        (set! e (fl+ e (fl* 0.5 (fl* (get-val b i MASS) v-sq))))
        (do ([j (fx+ i 1) (fx+ j 1)])
            ((fx= j NBODIES))
          (let* ([dx (fl- ix (get-val b j X))]
                 [dy (fl- iy (get-val b j Y))]
                 [dz (fl- iz (get-val b j Z))]
                 [distance (flsqrt (fl+ (fl* dx dx) (fl+ (fl* dy dy) (fl* dz dz))))])
            (set! e (fl- e (fl/ (fl* (get-val b i MASS) (get-val b j MASS)) distance)))))))))

(define (main)
  (let* ([args (command-line-arguments)]
         [n (if (null? args) 10000 (string->number (car args)))]
         [b bodies-data])

    (offset-momentum! b)

    (let ([start-time (cpu-time)])
      (do ([i 0 (fx+ i 1)])
          ((fx= i n))
        (advance! b 0.01))

      (let* ([end-time (cpu-time)]
             [duration (- end-time start-time)])
        (printf "~,9f~%" (energy b))
        (printf "timing: ~d ms~%" duration)))))

(main)

