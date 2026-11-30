# SKKU stack audit — 2026-11-30

Scope: open SKKU PRs #28–#60 (33). Seven other open PRs #21–#27 are excluded.
Main snapshot 54d0c83ab3e421c6112f251756f8226949c5e84d; audited tip 040591c9c1a4b389eb18ff028bdc1cd8054921d2.
Compare: 108 commits ahead, zero behind; each PR's base SHA equals the previous head SHA, with #28 based on main. All 33 reported mergeable against their own base, not a blanket main approval. Changes are confined to skku_paper/ and .github/workflows/skku-*.

## PR-head Actions evidence
| PR | Run IDs | Result |
|---|---|---|
| 28 | 46280336630 | pass |
| 29 | 46281094410 | pass |
| 30 | 46284812375, 46284812404 | pass |
| 31 | 46285691329, 46285691325 | cursor failure; pilot pass |
| 32 | 46286101480, 46286101517 | pass |
| 33 | 46287156540, 46287156466 | pass |
| 34 | 46288502332, 46288502318 | pass |
| 35 | 46289157522, 46289157612 | pass |
| 36 | 46289594874, 46289594876 | pass |
| 37 | 46290066563, 46290066612 | pass |
| 38 | 46290376405, 46290376373 | screen pass; pilot failure |
| 39 | 46290690973, 46290691092 | pass |
| 40 | 46290958628, 46290958708 | pass |
| 41 | 46291297354, 46291297252 | pass |
| 42 | 46291607963, 46291607925 | pass |
| 43 | 46291980260, 46291980305 | pass |
| 44 | 46292547402, 46292547507 | pass |
| 45 | 46293082987, 46293082795 | pass |
| 46 | 46293524982, 46293525092 | pass |
| 47 | 46293932626, 46293932574 | pass |
| 48 | 46294332441, 46294332425 | pass |
| 49 | 46294634072, 46294634124 | pass |
| 50 | 46294940478, 46294940340 | pass |
| 51 | 46295266245, 46295266356 | pass |
| 52 | 46295551950, 46295551889 | pass |
| 53 | 46295881754, 46295881703 | pass |
| 54 | 46296242512, 46296242465 | pass |
| 55 | 46296449235 | pass |
| 56 | 46296642439 | pass |
| 57 | 46296827657 | pass |
| 58 | 46297013531 | pass |
| 59 | 46297254900, 46297254871, 46297254918 | pass |
| 60 | 46325455030, 46325455043 | pass |

61 observed PR-triggered runs, 59 successful, two failed. #31 job 141417686730 failed at live resume: BLOCKED_AUTH (free key required). #38 job 141432400340 failed in live pilot: HTTP 429. No claim that historical failures were erased or that live collection is now verified.

## Remediation and gate
Separate offline PR regression from manual live pilot; cursor live workflow is manual only. Manual live failures remain failures. Other bounded historical workflows are unchanged. No main merge: first verify PR regression, audit remaining workflow triggers and artifact expiry/recovery, and resolve live OpenAlex authentication. Do not promote staging or change unrelated repos. Current CI audit covers PR-triggered runs exposed by connector, not schedule/dispatch history or all branch protection settings.
