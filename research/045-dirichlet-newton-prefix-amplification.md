# 연구 045 — Dirichlet–Newton 곱셈 보정과 정확한 앞부분 제곱 확대

2026-12-17. 독립 RH 증명 **미완료**. 시작 HEAD 4d17ba7191152eb578311bae10eb9fa96062c507. 최근 커밋 8건과 연구044 문서·코드·그래프, 연구041 guard, 연구026 보충 문서를 읽음. 기존 파일은 변경하지 않는다.

## 1. 인간용 핵심 논증
유한 지지 실수 계수 q(1)=1, sum q(k)/k=0, q(k)=-c_k (k>=2).
A_q(n)=sum q(k) floor(n/k), r(n)=1-A_q(n) (n>=1), A_q(0)=0.
정규화로 r(n)=1+sum q(k){n/k} 이므로 r은 유계이고 E=sum r(n)^2/[n(n+1)]<infty, r(1)=0.
Dirichlet convolution *, 항등원 delta, 상수함수 1_arith를 정의한다.
b=q*1_arith-delta. b(1)=0, n>=2에서 b(n)=-Delta r(n).
M>=2, b_M=b on 2..M, zero elsewhere.
새로운 유한 계수 생성식:
    q_new = q*(delta-t b_M).
q_new(1)=1, sum q_new(k)/k=(sum q(k)/k)(1-t sum b_M(k)/k)=0.
유한 지지라 곱의 평가에서 무한급수 교환 없음. 보정의 지지 상한은 LM (L=기존 지지 상한).

## 2. 두 독립적인 계산 경로
합성곱 전개로
    b_new = b-t b_M-t b*b_M.
t=1이고 r(1..K)=0, M>=(K+1)^2-1이면 b와 b_M의 최초 비영 인덱스가 K+1 이상.
n<= (K+1)^2-1에서 b=b_M, b*b_M=0 (두 인수 모두 >=K+1이어야 함).
따라서 b_new=0, r_new=0 on 1..(K+1)^2-1.
이는 Newton 역원 갱신의 유한 Dirichlet 버전이다. 수렴을 주장하지 않는다.
직접 floor(floor(n/m)/k)=floor(n/(mk))를 사용하면 별도로
    r_new(n)=r(n)+t sum_{2<=m<=min(M,n)} b(m) A_q(floor(n/m)).
t=1에서 b=-Delta r 이므로
    r_new(n)=r(n)-r(min(n,M))+sum_{m=2}^M Delta r(m) T_m r(n)
여기서 T_m r(n)=r(floor(n/m)) if n>=m, 0 otherwise.
r가 K까지 0이면 n<(K+1)^2에서 Delta r(m)≠0인 m>=K+1에 대해 floor(n/m)<=K. 따라서 직접식으로도 같은 prefix 결과를 얻는다.

## 3. 전체 에너지의 구성적 상한
w_n=1/[n(n+1)]. 양의 합을 m개 블록으로 묶으면
sum_{n=mk}^{m(k+1)-1} w_n=1/(mk)-1/(m(k+1))=w_k/m.
따라서 ||T_m r||_w^2=E/m (비음수 급수라 묶음 정당).
T_M^tail=sum_{n>M}w_n r(n)^2.
삼각부등식으로 t=1에 대해
    sqrt(E_new) <= sqrt(T_M^tail)+|r(M)|/sqrt(M+1)
                         +sqrt(E) sum_{m=2}^M |Delta r(m)|/sqrt(m).
이는 특정 후보의 무조건적 상한이나 마지막 계수 합이 작다는 보장이 없다.
v(n)=-sum b(m) A_q(floor(n/m))라 두면 일반 t에 대해 r_new=r-tv,
E_new=E-2t B+t^2 D, B=<r,v>, D=||v||^2.
D>0이고 B≠0일 때 적절한 t는 전체 오차를 감소시키나 t=1을 강제하면 실패 가능.
정확한 prefix 증폭과 전체 에너지 최소화가 서로 다르다.

## 4. 실제 검증 및 반례
synthesis/research045.js의 함수 본문 실행. BigInt 유리수, floor 방식과 Dirichlet 방식의 교차검사. 64비트 정수 격자로 처음 4096개 항을 바깥 방향 반올림한다. R=1+sum_{k>=2}|q(k)|, tail<=R^2/4097, 따라서 각 전체 무한 E는 [lo,hi]/2^64에 포함된다. 증가/감소는 정수 경계의 엄격한 비교로 판정한다. 아래 소수는 표시용이고 정확한 정수는 JSON에 기록한다.
- K=1, M=2, t=1/1: E 0.306730794 .. 0.308927523 -> 0.214479826 .. 0.218385122; decrease
- K=1, M=3, t=1/1: E 0.306730794 .. 0.308927523 -> 0.353126963 .. 0.365086934; increase
- K=1, M=3, t=1/2: E 0.306730794 .. 0.308927523 -> 0.244259296 .. 0.250361322; decrease
- K=2, M=8, t=1/1: E 0.098539090 .. 0.101529083 -> 0.120097955 .. 0.178738423; increase
- K=3, M=15, t=1/1: E 0.067555460 .. 0.070836994 -> 0.129979942 .. 0.307915017; increase
테스트: prefix 495, dilation 1600, convolution 1600, normalization 50, block mass 112, normalization rejection 1, strict whole-energy comparisons 5. JS 함수 본문 실행; Node CLI 미실행. K=1,2,3 완전 Newton의 앞부분은 각각 3,8,15까지 0이지만 E 증가. K=1 M=3 t=1/2는 감소하나 prefix 제곱 확대는 보장하지 않는다.
그래프 14 nodes, 16 edges, invalid graphs rejected 3, eligible verified premises 0. 신규 학습 예제 5개, neural 재학습 미실행.
Lean/Lake/Elan 실행 환경 미발견(환경 점검); Node v22.16.0, PyTorch 2.10.0+cpu 확인. Lean 초안은 scalar 및 block identity만 포함하고 compile/axiom audit 미실행. 독립 동료 검토 및 학계 최초 여부 미확인.

## 5. 기존 결과 재감사 및 다음 연구
연구044의 exact prefix 실험은 full E를 테스트하지 않았으나, 그 한 개 보정 계수 가족의 전체 수열은 연구026 보충에서 이미 Báez-Duarte 2000 Prop. 4.6의 B_N으로 식별되어 L2 비수렴을 논증했다. 이는 미해결 가족으로 다시 분류하지 않는다. 이번 Newton 가족의 전체 수열에 대해서는 별도 증명이 없다. 유한 E 비교가 RH 반례가 아니다.
다음: 여러 m의 dilation Gram에 대한 정확한 감소 증명서와 신경망 후보 순위화, prefix 보존과 에너지 감소의 공동 제약 분석. 무조건적 d_N^2->0이 남는다. 계산 정밀도나 prefix 증가만으로 RH 주장 금지.
참조: https://arxiv.org/abs/math/0202141 ; https://arxiv.org/html/math/0011254v1 (dilation invariance, natural approximation divergence); 외부 검증 https://math.mit.edu/~drew/erh/index.html (Dec 12, 2026, separate OpenAI ERH checks all pass, statement interpretation caveat), https://www.claymath.org/news/millennium-prize-problems-update/ (Dec 4, 2026). 외부 증명은 전제로 사용하지 않았다.
