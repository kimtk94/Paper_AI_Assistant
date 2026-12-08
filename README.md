# Paper AI Assistant

연구 보조 도구 저장소입니다. 석사 연구 본체([kimtk94/Master_Degree](https://github.com/kimtk94/Master_Degree))와 분리해 둡니다.

## 하는 일

- **논문 검색과 후속 주제 발굴**: 키워드나 질문을 주면 관련 논문을 찾고, 요약하고, 후속 연구 주제를 제안합니다. 기획은 [PAPER_AI_ASSISTANT_SPEC.md](PAPER_AI_ASSISTANT_SPEC.md)에 있습니다.
- **SKKU PubMed 연구 계보**: PubMed 소속 정보로 성균관대 연구의 이어짐을 그래프로 만듭니다. [SKKU_PUBMED_LINEAGE.md](SKKU_PUBMED_LINEAGE.md), `src/skku_pubmed_*.py`, 노트북 `notebooks/SKKU_PubMed_Lineage.ipynb`.
- **멀티오믹스 수집**: [MULTIOMICS_OPERATIONS.md](MULTIOMICS_OPERATIONS.md), `src/multiomics_*.py`, 예시 `examples/`.
- **OpenClaw 운영 설정**: [OPENCLAW_SETUP.md](OPENCLAW_SETUP.md), `ops/` 스크립트(번호 순서대로 실행).

## 구조

| 경로 | 내용 |
|---|---|
| `src/` | 검색, 계보, 멀티오믹스 코드 |
| `schemas/` | 논문 기록, 아이디어 기록 JSON 스키마 |
| `ops/` | 설치와 서비스 설정 스크립트 |
| `tests/` | 테스트 (`python -m unittest`) |

API 키나 인증 정보는 코드와 문서에 넣지 않습니다.
