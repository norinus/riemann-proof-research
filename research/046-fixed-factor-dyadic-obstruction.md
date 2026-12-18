# 연구 046 — 고정 Dirichlet 인수의 영점 장애와 dyadic 하한

2026-12-18. 독립 RH 증명 **미완료**. 시작 HEAD 9ead1f2235874b247a63c8467afb7609c0845f39. 최근 커밋 8건, 연구045 문서/코드/그래프, 연구041 guard, HEAD 변경 파일을 확인. AGENTS.md 조회는 404. 기존 파일을 보존한다.

## 1. 모든 곱셈 전용 보정의 고정 인수 장애
유한 지지 실수 계수 q(1)=1, sum q(k)/k=0. x>=1에서 A_q(x)=sum q(k)floor(x/k), R_q(x)=1-A_q(x). R_q는 bounded, E=integral_1^infty |R_q(x)|^2 dx/x^2=sum_n R_q(n)^2/[n(n+1)].
연구045의 초기 K=1 후보 q0=delta_1-2 delta_2. 임의의 유한 지지 실수 h(1)=1에 대하여 q=q0*h이면 q(1)=1, 정규화는 자동 유지된다. Newton, damped Newton 및 여러 dilation의 선형 결합을 곱셈으로 적용하는 경우에도 고정 인수 q0는 사라지지 않는다.

**정리:** 모든 이러한 q에 대하여 E >= 2-4(log 2)^2 > 39/500. 이는 RH를 가정하지 않는다.

증명: H=sum h(k)/k. x in [1,2)에서 R_q(x)=0, A_h(x/2)=0. A_q(y)=A_h(y)-2 A_h(y/2). 따라서 유한 망원합
    sum_{j=0}^J 2^(-j) R_q(2^j x)
      = 2-2^(-J)-2^(-J) A_h(2^J x).
A_h(y)=yH+O(sum|h(k)|) (finite support). J->infty에서 sum_{j>=1} 2^(-j) R_q(2^j x)=2-xH. q의 정규화로 R_q bounded라 좌변 절대수렴.
가중 Cauchy-Schwarz, sum_{j>=1} 2^(-j)=1:
    sum_{j>=1}2^(-j) R_q(2^j x)^2 >= (2-xH)^2.
양의 적분을 dyadic 구간으로 분할하고 Tonelli 적용:
    E >= integral_1^2 (2-xH)^2 dx/x^2
      = 2-4H log 2+H^2
      = 2-4(log 2)^2+(H-2 log 2)^2.
등호 달성이나 최적 하한임을 주장하지 않는다.
엄밀한 유리수 하한: log 2=2 sum_{j>=0} 3^(-(2j+1))/(2j+1). 처음 5항과 geometric tail upper 18/(88*3^11)를 더하면 U=189094979/272806380. 따라서 E>=2-4 U^2=1454749401341759/18605830242176100>39/500. 유리수 부등식을 실제 검사했다.

## 2. 복소해석으로 독립적이고 더 일반적인 장애
Q(s)=sum q(k)k^(-s). Re(s)>1에서 절대수렴하는 floor 급수 적분으로
    M_q(s)=integral_1^infty R_q(x)x^(-s-1)dx=(1-zeta(s)Q(s))/s.
R_q bounded이므로 좌변 Re(s)>0에서 해석적(콤팩트 부분영역의 지배수렴), Q(1)=0이라 zeta의 s=1 pole은 제거 가능. 항등정리로 확장. Cauchy-Schwarz:
    |M_q(s)|^2 <= E/(2 Re(s)-1), Re(s)>1/2.
고정 인수 Q_seed(s0)=0, Re(s0)>1/2, s0 != 1이면 모든 유한 Dirichlet 곱셈 후속 후보에
    E >= (2 Re(s0)-1)/|s0|^2 >0.
q0의 Q0(s)=1-2^(1-s)는 1+2 pi i j/log 2 (nonzero integer j)에서 영점. j=1을 사용하면 앞의 실변수 하한보다 약하지만 독립적인 장애가 된다. s=1은 zeta의 극 때문에 이 식의 적용 대상에서 제외한다. 리만 가설이나 임계영역 내 zeta 영점 존재를 가정하지 않는다.

## 3. 고정 인수의 정확한 판별과 탈출
유한 계수 q에 대해 q0|q (Dirichlet convolution) iff 모든 홀수 a에서 sum_{j>=0} 2^(-j) q(2^j a)=0. 필요성: q(2^j a)=h(2^j a)-2h(2^(j-1)a), weighted telescope. 충분성: 이 등식의 재귀식으로 h를 정의하면 각 홀수 사슬의 마지막 q 이후 h가 0이 되어 유한 지지. 정확한 유리수 검사로 탐색 후보를 분류할 수 있다. 이는 q0의 후속 경로에 대한 장애이며 모든 가중 근사 후보의 장애가 아니다.
구체적 탈출 후보 q=(1,-1,-1,-2/3) at indices 1..4. q(1)=1, Q(1)=0, R_q(1..3)=0. 홀수 a=3에서 사슬합=-1이므로 q0 인수 없음. 8192항의 72비트 바깥 방향 반올림과 tail bound Rmax^2/8193 (Rmax=1+sum_{k>=2}|q(k)|)로 전체 E upper 0.06922579869470641 (표시 근삿값), 엄밀하게 rational barrier보다 작다. 정확한 경계는 JSON. 이 예는 fixed-factor 경로 밖으로 실제 탈출 가능함을 보여준다. 이 후보 자체가 무한 수렴 수열은 아니다.

## 4. 검증 및 다음
수학적 방법: 대수적 망원합, Tonelli, Cauchy-Schwarz, 완전제곱식, 기하급수, 복소 Mellin 변환과 항등정리, 정확한 유리수 테스트. 수학적 논증은 draft이며 novelty/독립 동료검토 미확인.
실행: synthesis/research046.js 함수 본문과 커밋 후 원격 소스 재실행; telescopes 1152, finite Cauchy 1152, factor checks 28, dyadic block mass 8, prefix 22, 총 2362 named checks. 추가 rational barrier 및 escape interval 비교. 전체 E 구간 4건, Newton K=1->3->15의 prefix는 정확하나 energy 증가. Node CLI는 미실행. Lean/Lake/Elan 미발견, 직접 git ls-remote DNS 실패; 연결 도구로 읽기/커밋 가능. Lean 대수 초안 compile/axioms 미실행.
신경망에는 fixed-factor obstruction과 additive escape를 분리된 학습 예제로 제공; proof ranking에 draft를 검증 완료 전제로 유입시키지 않는다. 신경망 재학습/통합은 미실행.
다음: 고정 Dirichlet 인수를 강제하지 않는 additive correction/여러 seed의 합, prefix 보존 선형제약과 전체 에너지 감소의 결합. 무조건적인 d_N^2->0 미해결. 기존 Newton 정리의 prefix 증폭은 참이지만 K=1 고정 인수 family 전체는 수렴 불가능. 기존 기록은 그대로 둔다.

출처: https://arxiv.org/abs/math/0202141 (정수 배율 기준), https://dlmf.nist.gov/25.2 (zeta 해석적 연속과 극). 외부 검증 https://math.mit.edu/~drew/shortgrh/ (2026-11-27, Mathlib RH 포함), https://math.mit.edu/~drew/alpoge-anon-claude/index.html (2026-12-16, 가독성판 전체 checker 통과 보고; statement 의미 검토는 별개), https://www.claymath.org/millennium/riemann-hypothesis/ (2026-12-18 조회 Active). 외부 증명을 독립 논증의 전제로 사용하지 않았다.
