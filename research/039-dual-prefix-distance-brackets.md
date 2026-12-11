# 연구 039 — 삼각 역변환 쌍대 제곱합과 유한 최적 거리의 양방향 증명서

2026-12-11. 독립 RH 증명 미완료. 시작 main HEAD dd1cd8a1abd5a2f3a7923ba5a40da4216390828c. 최근 8개 커밋, 연구038 논증/JS/그래프/Lean, 연구037 코드, 027 및 029의 주기 이차식, 026 보충의 실패 사례, 028의 쌍대 장벽, RESEARCH.md, neural/model.py 및 train_research029.py 확인. 기존 파일은 변경하지 않는다.

## 1. 목표 및 새 수학적 관계식

w_n=1/[n(n+1)], f_k(n)=(n mod k)/k, h_k=f_k-(k+1)f_(k+1)/k, r0=1-2f2. S_N=span(h_2,...,h_N), d_N=dist(r0,S_N) in weighted ell2. M>=N>=2. 유리수 또는 실수 후보 t=(t_2,...,t_N)의 잔차 r=r0-sum t_k h_k에 대해

    P=sum_(n=1)^M w_n r(n)^2,
    delta_k=sum_(n=1)^M w_n r(n) h_k(n).

delta는 기울기 -2delta의 절반(부호 반대)이다. 비교할 임의 후보 t+u의 차이 v=sum u_k h_k는 v(1)=0이다. 연구038의 뫼비우스 역변환에서

    b(k,d)=(k/d) sum_(m<=k/d) mu(m)/m  (d>=2; d>k이면 0),
    A_kj=b(k,j+1)-b(k,j), 2<=j<=k,
    u_k=sum_(j=2)^k A_kj v(j).

이는 -sum b(k,d)(v(d)-v(d-1))를 유한 부분합한 결과다. 따라서 새로운 쌍대 단항식과 이차식을 정의한다.

    L_j=sum_(k=j)^N delta_k A_kj,
    J=sum_(j=2)^N j(j+1)L_j^2.

정확히 sum delta_k u_k=sum L_j v(j). Cauchy-Schwarz에 의해 |sum delta_k u_k| <= sqrt(J)*||v||_(w,1..M). x=||v||_(w,1..M)이라 하면

    P(t+u) = P - 2 sum delta_k u_k + x^2
           >= P - J + (x-sqrt(J))^2 >= P-J.

전체 꼬리는 비음수이고 t+u는 임의이므로 새 핵심 공식은

    max(0,P-J) <= d_N^2 <= P+T_M(t).                 (1)

T_M은 실제 무한 꼬리이다. 이 하한은 단순한 유한 그람 행렬 수치 고윳값에 의존하지 않는다. J는 첫 N점의 쌍대 가중 노름이고 M=N이면 유한 prefix 최소화의 정확한 보정량이다(삼각 역변환으로 v(2..N)가 자유). M>N에서는 상한이 더 보수적일 수 있다. 무한 공간의 거리 d_inf에 대한 양의 하한으로 해석할 수 없다.

## 2. 엄밀한 상한과 가변 정밀도

연구027의 검증된 인간 논증을 재사용한다. 유리수 잔차를 r(n)=(D-sum a_k(n mod k))/D로 표현한다. 분자 제곱의 상수, 대각 (a_k(n mod k))^2-2D a_k(n mod k), 비대각 2 a_i a_j(n mod i)(n mod j)를 분해한다. 각 항은 각각 k 또는 lcm(i,j)의 주기를 가진다. 전체 LCM을 열거할 필요 없다.

각 성분의 주기 평균과 cutoff M 다음 위상에서의 중심화 누적합 최소/최대를 정확한 정수로 계산하고, 합산/정규화하여 A,L,U를 얻으면 Abel 부분합과 양의 가중치 차로

    max(0,A/(M+1)+L/[(M+1)(M+2)]) <= T_M
         <= A/(M+1)+U/[(M+1)(M+2)].

P와 delta의 항별 유리수를 2^p 격자에서 바깥 방향으로 반올림하여 구간을 얻는다. 부호를 고려한 정확한 유리수 구간 곱/합으로 각 L_j의 절댓값 상한 및 J_U를 계산한다. 최종 인증식:

    max(0,P_L-J_U) <= d_N^2 <= P_U+T_U.

구간 폭의 반올림 오차는 각 합에 대해 최대 M/2^p. 코드 bracket은 임의의 양의 정수 bits와 유리수 후보를 받는다(실제 자원 제약 존재). suggest는 오직 배정밀도 prefix 선형계 풀이 + 2^32 격자 후보 제안이며 신뢰되지 않는다. 정확한 후보가 주어졌을 때 인증은 모두 BigInt 유리수로 수행한다. 유한 행렬의 실수 해나 고윳값을 인증으로 사용하지 않는다.

고정 N에서의 계산 가능성: M>=N이면 삼각 독립성으로 prefix Gram 양의 정부호이고 원소가 유리수이므로 정확한 유리수 해를 구할 수 있다(이번 suggest에는 이 풀이를 구현하지 않음). 그 최적해에서 delta=0이다. prefix 최소화 잔차 노름은 ||r0|| 이하이므로 v의 첫 N점 노름과 역변환 계수도 고정 N에서 균일하게 유계이다. 따라서 전체 잔차 절댓값 상한 R이 M에 대해 유계이며 T_M<=R^2/(M+1) ->0이다. p를 충분히 높이면 구간 폭도 0으로 보낼 수 있다. 이는 고정 N에서 양방향 계산이 가능하다는 정리이며, N이 증가할 때의 uniform upper bound가 아니다.

## 3. 실제 실행 결과 (바깥쪽 소수 반올림)

| N (h_2..h_N) | M | d_N^2 lower | d_N^2 upper |
|---:|---:|---:|---:|
| 4 | 2048 | 0.037959253993 | 0.038051591844 |
| 8 | 4096 | 0.025484579130 | 0.025526642553 |
| 16 | 8192 | 0.017926290789 | 0.017948965515 |
| 32 | 8192 | 0.014043601697 | 0.014074911376 |

bits=72. N=32의 동일 유리수 후보 실제 전체 E는 [0.014070361198,0.014074911376]; 꼬리 증명서 폭 <=0.000004550177. J_U는 네 사례 모두 10^-12 이하(바깥 반올림). 이 값은 유한 prefix 목적함수와 전체 목적함수를 엄밀히 분리한다. N=4 하한이 N=8 상한보다 큰 실제 인증 사례는 제한된 공간의 하한을 전체 공간의 하한으로 사용하면 안 된다는 반례다. N=32의 상한은 이전 연구038의 4단계 상한 0.033709522682보다 작지만, 무한 차원 극한이 0이라는 근거는 아니다. N=32 후보 유리수 계수 및 재현 자료는 data/research039-dependencies.json에 저장한다.

## 4. 검증 및 환경

실제 JS 실행: 66개 정확한 역변환 원소 검증, 6개 정밀도/절단 비교(24/72 bits, M=256/512), 11개 섭동된 prefix 하한 검증, 3개 전체 주기와 성분 분해 구간 비교, 4개 유한 최적거리 증명서. 등록 후 GitHub blob 33f8f19067884e7dfbaff919a14838dae9e5772c의 함수 본문을 다시 읽어 실제 재실행하고 동일 결과 확인. 재현 명령: node synthesis/research039.js. Node CLI 자체는 이번에 실행하지 않았다. 무한 꼬리 포함은 위 수학적 상한을 적용한 것이지 수치 실험을 무한 명제 증명으로 간주한 것이 아니다.

그래프 15노드/19간선: 위상 순서, 중복, 누락 및 open-premise leakage 검사 통과. 4개 학습 예제 및 정확한 후보 데이터를 추가. 신경망 모델 재학습 및 기존 selector와의 통합 미실행. 기존 Research038 global selector의 10^18 고정 정밀도를 이번 bracket에서 가변 dyadic precision으로 개선했지만 전역 탐욕 선택기에 통합하지 않았다.

Lean/Elan/Lake는 로컬에 없음. git ls-remote도 DNS 실패로 로컬 설치 차단. 대신 독립 verification/lean039 구성에 Lean v4.35.0과 Mathlib 56a005855ea17e0b0958f73ec801ae140b0a1679를 고정(공식 Mathlib v4.35.0 tag 및 lean-toolchain 파일 확인). lakefile TOML은 Python tomllib로 실제 파싱 성공, check.sh Bash 구문 검사 통과, 실행은 Lake/Elan missing 오류와 종료코드 127을 정확히 반환. 로컬 검사 파일의 Git blob 해시가 원격과 일치. bash verification/lean039/check.sh 로 네트워크 가능한 환경에서 검사 가능하나 의존성 다운로드, manifest 생성, Lean 컴파일 및 공리 감사 자체는 미실행. CI는 이번에 활성화하지 않음. Lean 코드에는 스칼라 완전제곱 부등식 및 구간 연결만 작성(전체 해석학 정리 아님).

## 5. 출처, 감사, 다음 단계

- Báez-Duarte 2002, https://arxiv.org/abs/math/0202141 (정수 배율 근사 기준); 연구031 및 037의 이산 anchored 변환.
- 연구027 Abel 주기 꼬리; 연구038 Möbius 삼각 역변환; 이번 증명은 그 조합과 Cauchy-Schwarz 및 완전제곱을 사용한다. 문헌 최초성 주장 없음.
- Lake TOML 문서 https://lean-lang.org/doc/reference/latest/Build-Tools-and-Distribution/Lake/ ; Mathlib toolchain https://github.com/leanprover-community/mathlib4/blob/v4.35.0/lean-toolchain 및 정확한 커밋 https://github.com/leanprover-community/mathlib4/commit/56a005855ea17e0b0958f73ec801ae140b0a1679 .
- MIT https://math.mit.edu/~drew/shortgrh/ 확인 2026-12-11, 마지막 갱신 2026-11-27 17:27 UTC; 외부 증명의 Lean 및 독립 검증기 통과 보고, 가독성 판본 추가 실행 1건 메모리 부족. 직접 재현하거나 전제로 사용하지 않음. CMI https://www.claymath.org/millennium/riemann-hypothesis/ Active.

RH 가정, 확률적 소수 독립성, 외부 증명에 대한 의존 없음. 기존 근사 기준 및 유한 선형대수에 의존. 독립 동료 검토와 형식 공리 감사 미실시. 다음: 유한 d_N^2의 실제 해법을 완전 유리수 선형계 및 전체 꼬리까지 반영한 gradient 구간으로 개선하고, 산술 구조에서 N에 균일한 상한 h(N)->0을 찾는다. 가변 정밀도를 전역 선택기에 통합한다. 단순히 d_N^2의 단조 감소 또는 유한 브래킷으로 RH를 주장하지 않는다. 독립 RH 증명 미완료.
