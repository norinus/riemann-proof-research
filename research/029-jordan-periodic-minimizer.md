# 연구 029 — Jordan 약수 변환, 정확한 주기 최적화의 실패 및 목표 조건 신경망
2026-12-01. 독립 RH 증명 미완료. 시작 HEAD 8be3dc06ed4dae996e661d4af6c074a8209b05f5. 최근 커밋 10건 목록, 연구028 논증/소스/그래프/Lean 초안, 연구026과 027 및 HUMAN_FORMULA_OBJECTIVE, neural/model.py 및 train_research023.py를 확인했다. 기존 파일은 보존한다.

## 1. 저차 다항식의 정확한 대각화
N>=2, c=(c_2,...,c_N) 실수, f_k(n)=(n mod k)/k, r(n)=1-sum c_k f_k(n), E=sum_{n>=1} r(n)^2/[n(n+1)]. A는 전체 공통 주기에서의 r(n)^2 평균이다. 연구027의 CRT 공분산 공식에 의해
    A=(1-sum c_k(k-1)/(2k))^2 + (1/12) sum_{i,j} c_i c_j (gcd(i,j)^2-1)/(ij).
phi=J_1은 Euler totient, J_2는 Jordan totient. sum_{d|k} phi(d)=k, sum_{d|k} J_2(d)=k^2, J_2(d)>0. 이는 Mobius 반전 또는 소인수별 곱 J_2(d)=d^2 prod_{p|d}(1-p^-2)에서 확인된다.
    z_d=sum_{d|k,k<=N} c_k/k (2<=d<=N).
이 변환은 위쪽 삼각행렬(대각 1/d)이므로 가역이다. 역변환 c_k=k sum_{m<=N/k} mu(m) z_(km).
따라서 기존 이차형식은
    A=(1-(1/2)sum_{d=2}^N phi(d) z_d)^2 + (1/12)sum_{d=2}^N J_2(d) z_d^2.
이는 정확한 제곱합이며 LCM 열거가 필요 없다.

## 2. 유일한 전역 최소화 계수의 닫힌 공식
S_N=sum_{d=2}^N phi(d)^2/J_2(d), t=1/(1+3 S_N). 다음을 정의한다.
    z_d*=6t phi(d)/J_2(d).
그러면 1-(1/2)sum phi z*=t. u_d=z_d-z_d*, U=sum phi(d)u_d. 전개 및 선형항의 상쇄로
    A(z)=t+U^2/4+(1/12)sum J_2(d)u_d^2.
따라서 z*는 유일한 전역 최소점이며 A_min=t. 양의 제곱합에 의한 직접증명이다. 원래 계수는 위 역변환으로 정확하게 결정된다.

## 3. 이 최적화 방법의 실패를 극한까지 증명
phi(d)^2/J_2(d)<=1 (소인수 곱에서 확인), 또 J_2(d)<=d^2.
sum_{d<=N} phi(d)/d = sum_{j<=N} (mu(j)/j) floor(N/j) >= N(1-sum_{j>=2}1/j^2) >= N/4.
Cauchy-Schwarz에 의해 S_N >= (N/4-1)^2/(N-1) >= N/64 for N>=8. 따라서 t=Theta(1/N) (t<=64/(3N)).
phi(d)/J_2(d)=1/[d prod_{p|d}(1+1/p)]<=1/d. 따라서 |z_d*|<=6t/d.
역변환과 삼각부등식으로 R=sum|c_k*| <= sum_d |z_d*| sigma(d) <= 6t sum_{d<=N} sigma(d)/d <= (21/2)Nt <=224 (N>=8). 마지막은 sum sigma(d)/d = sum_{j<=N} floor(N/j)/j <= N sum_{j>=1}j^-2 <=7N/4.
마찬가지로 Rw=sum|c_k*|/k <= sum_d |z_d*| tau(d) <= 6t H_N^2 = O(log^2 N/N). 여기서 sum tau(d)/d <= H_N^2는 약수쌍으로 합산한 결과다.
모든 n에서 |1-r(n)|<=min(R,n Rw) (f_k(n)<=min(1,n/k)). 그래서
    |E-1| <= (2+R)[Rw(H_(N+1)-1)+R/(N+1)] = O(log^3 N/N).
이는 1..N과 그 이후를 나누어 |r^2-1|<= (2+R)|r-1| 및 망원합을 사용한 것이다. 따라서
    A(c*) -> 0,    E(c*) -> 1.
연구027의 임의 후보 반례를 강화하여 주기 평균의 정확한 전역 최소해 자체가 잘못된 목적함수임을 보였다. RH의 반례가 아니다. 이 결과는 RH 가정 없이 성립하며 연구028의 질량 하한과 일관된다. 실제 가중 오차를 최소화하는 계수의 극한은 아직 모른다. 학계 최초 여부는 확인하지 않았다.

## 4. 실제 실행 및 신경망 구조 감사
Python 3.13.5: python synthesis/research029.py와 동일한 코드 실행, 5/5 unittest 통과(0.224s). 100개 약수 항등식 세트, N=2..24의 69개 제곱완성 사례, N=2..8의 직접 주기 합, N=2..100의 질량/점별 상한, 3개 꼬리 구간 검사. 실행 코드 원격 blob 90ed6372d1ed8e84d91d210dd03d18b09983f9c9 일치 확인. 유한 검사는 무한 극한의 증명이 아니다. 극한의 근거는 3절의 직접 부등식이다.
기존 neural/model.py의 score=Linear(concat(h_i,g))는 w_h h_i+w_g g+b. 고정 후보 그래프에서는 목표 g의 항이 모든 후보에 동일하므로 순위가 목표에 따라 달라질 수 없다(동점 및 수치오차 제외). 이 구조적 결함을 수정하는 InteractionRanker를 별도 파일로 추가한다: Linear -> ReLU -> Linear. 기존 코드 유지.
실제 PyTorch 2.10.0+cpu, seed29, deterministic, 7개 학습 목표, 모델별 280회 optimizer step, heldout weighted_limit 목표 및 이후 노드를 모든 학습 후보에서 제외. 15노드 그래프의 위상순서/중복/누락/미증명 의존성 검사 실행 통과.
기존 모델 loss 0.6913119044 -> 0.3964748830, 신규 0.6913219265 -> 0.1295584803. 동일 후보 그래프에서 두 목표의 평균 제거 logit 최대 차이 기존 4.768e-7, 신규 8.65984. 목표별 상대점수 변경 기능은 확인했으나 실제 순위 일반화는 두 모델 모두 heldout hits@2=0/2로 실패했다. 한 개의 holdout과 작은 수작업 그래프이므로 일반화 개선을 주장하지 않는다. 학습 결과는 수학적 증명과 별개이며 학습 레이블도 형식검증 결과가 아니다. 실행 모델 blob 8215e4c066dc955895e1bbf6522b11791f215026 및 새 학습 스크립트 4df23ba3636cb7c69f7112d8e4878240ea55c20b, 그래프 038daf14a7ae79bfabcca493774e2a80d7c99fd0 일치.
Lean/lake 실행 파일 부재 확인. lean/Research029.lean은 스칼라 제곱완성 보조정리 초안으로만 추가한다. 컴파일 및 형식적 공리 의존성 감사 미완료.

## 5. 출처와 미해결 문제
Báez-Duarte 정수 배율 근사 기준 https://arxiv.org/abs/math/0202141 ; NIST DLMF Jordan 함수 https://dlmf.nist.gov/27.2 및 Mobius 반전 https://dlmf.nist.gov/27.5. 연구027의 CRT 공분산과 고전 제곱합을 결합했다.
외부 검증 기록 https://math.mit.edu/~drew/shortgrh/ 재확인: 2026-11-27 17:27 UTC 갱신 이후 페이지에 새 갱신 표시 없음. CMI https://www.claymath.org/millennium/riemann-hypothesis/ Active 표시. 외부 증명을 이 프로젝트 전제로 사용하지 않는다.
다음: A 최소화 경로를 증명 후보에서 제외하고 실제 가중 E의 양의 가중 제곱합을 약수 변환 좌표에서 직접 분석한다. 특히 z*의 목표함수 불일치 원인을 반영한 저차 보정항과 E->0의 균일 상한을 탐색한다. 신경망은 목표 조건 점수 개선 이후 독립 학습 데이터 확장이 필요하다. Lean 및 독립 재검증 필요. 독립 RH 증명 미완료.
