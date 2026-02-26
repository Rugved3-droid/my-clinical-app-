# Clinical Score Generator

Generate validated clinical decision support scoring tools with FHIR-compliant data capture and persistence.

## When to Use

Invoke `/clinical-score` when you need to:
- Add a new validated clinical scoring tool (HEART, qSOFA, WELLS, CHA2DS2-VASc, etc.)
- Create FHIR Questionnaire forms for clinical score data capture
- Generate score calculation logic with risk stratification
- Map clinical score results to FHIR Observations

## Supported Scores

| Score | Domain | Inputs | Output |
|-------|--------|--------|--------|
| HEART | Chest pain risk | History, ECG, Age, Risk factors, Troponin | 0–10 → Low/Moderate/High |
| qSOFA | Sepsis screening | RR ≥22, Altered mentation, SBP ≤100 | 0–3 → ≥2 suggests sepsis |

## Implementation Layers

### Layer 1: Scoring Engine (pure logic)

```
lib/clinical-scores/
  types.ts              Shared interfaces (ClinicalScore, ScoreResult, RiskCategory)
  heart-score.ts        HEART score calculator
  qsofa.ts              qSOFA calculator
  index.ts              Score registry
```

**Types:**

```typescript
// lib/clinical-scores/types.ts

export type RiskCategory = 'low' | 'moderate' | 'high' | 'critical';

export interface ScoreResult {
  /** Numeric score value */
  score: number;
  /** Maximum possible score */
  maxScore: number;
  /** Risk stratification */
  risk: RiskCategory;
  /** Human-readable interpretation */
  interpretation: string;
  /** Recommended clinical action */
  recommendation: string;
}

export interface ClinicalScoreDefinition {
  /** Unique identifier (used as questionnaire ID) */
  id: string;
  /** Display name */
  name: string;
  /** Clinical domain */
  domain: string;
  /** Citation / validation reference */
  reference: string;
  /** LOINC code if one exists */
  loincCode?: string;
  /** Calculate score from questionnaire response answers */
  calculate(answers: Record<string, number>): ScoreResult;
}
```

**Calculator pattern:**

```typescript
// lib/clinical-scores/heart-score.ts

import { ClinicalScoreDefinition, ScoreResult } from './types';

export const HEART_SCORE: ClinicalScoreDefinition = {
  id: 'heart-score',
  name: 'HEART Score',
  domain: 'Chest Pain Risk Stratification',
  reference: 'Six AJ, et al. Neth Heart J. 2008;16(6):191-196.',
  calculate(answers: Record<string, number>): ScoreResult {
    const total = (answers.history ?? 0)
      + (answers.ecg ?? 0)
      + (answers.age ?? 0)
      + (answers.risk_factors ?? 0)
      + (answers.troponin ?? 0);

    if (total <= 3) {
      return {
        score: total,
        maxScore: 10,
        risk: 'low',
        interpretation: 'Low risk for major adverse cardiac event (MACE)',
        recommendation: 'Consider early discharge with outpatient follow-up. 0.9–1.7% risk of MACE at 6 weeks.',
      };
    }
    if (total <= 6) {
      return {
        score: total,
        maxScore: 10,
        risk: 'moderate',
        interpretation: 'Moderate risk for MACE',
        recommendation: 'Admit for observation and further workup. 12–16.6% risk of MACE at 6 weeks.',
      };
    }
    return {
      score: total,
      maxScore: 10,
      risk: 'high',
      interpretation: 'High risk for MACE',
      recommendation: 'Aggressive treatment including early invasive strategy. 50–65% risk of MACE at 6 weeks.',
    };
  },
};
```

```typescript
// lib/clinical-scores/qsofa.ts

import { ClinicalScoreDefinition, ScoreResult } from './types';

export const QSOFA_SCORE: ClinicalScoreDefinition = {
  id: 'qsofa',
  name: 'qSOFA (Quick SOFA)',
  domain: 'Sepsis Screening',
  reference: 'Seymour CW, et al. JAMA. 2016;315(8):762-774.',
  loincCode: '76504-7',
  calculate(answers: Record<string, number>): ScoreResult {
    const total = (answers.respiratory_rate_high ?? 0)
      + (answers.altered_mentation ?? 0)
      + (answers.systolic_bp_low ?? 0);

    if (total < 2) {
      return {
        score: total,
        maxScore: 3,
        risk: 'low',
        interpretation: 'qSOFA negative — low suspicion for sepsis',
        recommendation: 'Continue standard assessment. Re-evaluate if clinical picture changes.',
      };
    }
    return {
      score: total,
      maxScore: 3,
      risk: 'high',
      interpretation: 'qSOFA positive — sepsis likely',
      recommendation: 'Obtain lactate, blood cultures. Assess for organ dysfunction (full SOFA). Consider early antibiotics and fluid resuscitation.',
    };
  },
};
```

### Layer 2: FHIR Questionnaires for Data Capture

```typescript
// lib/questionnaires/clinical-scores.ts

import { QuestionnaireBuilder } from '@spezivibe/questionnaire';

export const HEART_SCORE_QUESTIONNAIRE = new QuestionnaireBuilder('heart-score')
  .title('HEART Score Assessment')
  .description('Risk stratification for acute coronary syndrome')
  .addChoice('history', 'History — How suspicious is the patient history?', {
    required: true,
    answerOption: [
      { value: '0', display: 'Slightly suspicious (nonspecific)' },
      { value: '1', display: 'Moderately suspicious' },
      { value: '2', display: 'Highly suspicious (typical ACS presentation)' },
    ],
  })
  .addChoice('ecg', 'ECG — What are the ECG findings?', {
    required: true,
    answerOption: [
      { value: '0', display: 'Normal' },
      { value: '1', display: 'Non-specific repolarization abnormality' },
      { value: '2', display: 'Significant ST deviation' },
    ],
  })
  .addChoice('age', 'Age — Patient age range?', {
    required: true,
    answerOption: [
      { value: '0', display: '< 45 years' },
      { value: '1', display: '45–64 years' },
      { value: '2', display: '≥ 65 years' },
    ],
  })
  .addChoice('risk_factors', 'Risk Factors — How many are present?', {
    required: true,
    answerOption: [
      { value: '0', display: 'No known risk factors' },
      { value: '1', display: '1–2 risk factors (HTN, DM, smoking, obesity, hyperlipidemia, family hx)' },
      { value: '2', display: '≥ 3 risk factors or history of atherosclerotic disease' },
    ],
  })
  .addChoice('troponin', 'Troponin — Initial troponin result?', {
    required: true,
    answerOption: [
      { value: '0', display: '≤ normal limit' },
      { value: '1', display: '1–3× normal limit' },
      { value: '2', display: '> 3× normal limit' },
    ],
  })
  .build();

export const QSOFA_QUESTIONNAIRE = new QuestionnaireBuilder('qsofa')
  .title('qSOFA Assessment')
  .description('Quick Sequential Organ Failure Assessment for sepsis screening')
  .addChoice('respiratory_rate_high', 'Respiratory Rate ≥ 22 breaths/min?', {
    required: true,
    answerOption: [
      { value: '0', display: 'No (RR < 22)' },
      { value: '1', display: 'Yes (RR ≥ 22)' },
    ],
  })
  .addChoice('altered_mentation', 'Altered mentation (GCS < 15)?', {
    required: true,
    answerOption: [
      { value: '0', display: 'No (GCS 15, alert and oriented)' },
      { value: '1', display: 'Yes (any alteration in mental status)' },
    ],
  })
  .addChoice('systolic_bp_low', 'Systolic Blood Pressure ≤ 100 mmHg?', {
    required: true,
    answerOption: [
      { value: '0', display: 'No (SBP > 100)' },
      { value: '1', display: 'Yes (SBP ≤ 100)' },
    ],
  })
  .build();
```

### Layer 3: FHIR Observation Mapping

Extend `packages/medplum/src/utils/fhir-mapping.ts` to persist score results:

```typescript
const CLINICAL_SCORE_SYSTEM = 'http://spezivibe.com/fhir/CodeSystem/clinical-score';

export function clinicalScoreToObservation(
  scoreResult: ScoreResult,
  scoreDefinition: ClinicalScoreDefinition,
  patientId: string,
): Observation {
  return {
    resourceType: 'Observation',
    status: 'final',
    code: {
      coding: [
        // Use LOINC if available
        ...(scoreDefinition.loincCode
          ? [{ system: 'http://loinc.org', code: scoreDefinition.loincCode, display: scoreDefinition.name }]
          : []),
        // Always include app-specific code
        { system: CLINICAL_SCORE_SYSTEM, code: scoreDefinition.id, display: scoreDefinition.name },
      ],
    },
    subject: { reference: `Patient/${patientId}` },
    effectiveDateTime: new Date().toISOString(),
    valueInteger: scoreResult.score,
    interpretation: [{
      coding: [{
        system: 'http://terminology.hl7.org/CodeSystem/v3-ObservationInterpretation',
        code: scoreResult.risk === 'low' ? 'L' : scoreResult.risk === 'high' ? 'H' : 'N',
        display: scoreResult.interpretation,
      }],
    }],
    note: [{ text: scoreResult.recommendation }],
  };
}
```

### Layer 4: UI Integration

**Option A — Reuse existing questionnaire flow:**

```typescript
// Navigate from any screen
router.push({
  pathname: '/questionnaire/[id]',
  params: { id: 'heart-score', taskId: optionalTaskId },
});
```

The existing `app/questionnaire/[id].tsx` already renders any FHIR Questionnaire and stores the response. Add a post-submission callback to calculate and display the score.

**Option B — Dedicated clinical score screen:**

```
app/
  clinical-score/
    _layout.tsx         Stack layout
    index.tsx           Score selection (list of available scores)
    [id].tsx            Score form + result display
    result.tsx          Detailed result with interpretation
```

Register in `app/_layout.tsx`:
```tsx
<Stack.Screen name="clinical-score" options={{ headerShown: false }} />
```

## LOINC Codes

| Score | LOINC | Status |
|-------|-------|--------|
| qSOFA total | `76504-7` | Standard |
| HEART Score | — | No standard LOINC; use app code system |
| WELLS DVT | `96822-6` | Standard |
| CHA2DS2-VASc | `96825-9` | Standard |
| MELD | `75923-0` | Standard |

## FHIR Compliance

- Score results stored as `Observation` with `valueInteger` for numeric score
- Use `Observation.interpretation` for risk category (HL7 v3 interpretation codes)
- Use `Observation.note` for clinical recommendation text
- Link to source `QuestionnaireResponse` via `Observation.derivedFrom`
- Use standard LOINC codes when available; fall back to app code system

## Testing

```typescript
// lib/clinical-scores/__tests__/heart-score.test.ts

describe('HEART Score', () => {
  it('classifies low risk (0-3)', () => {
    const result = HEART_SCORE.calculate({
      history: 0, ecg: 0, age: 1, risk_factors: 0, troponin: 0,
    });
    expect(result.score).toBe(1);
    expect(result.risk).toBe('low');
  });

  it('classifies moderate risk (4-6)', () => {
    const result = HEART_SCORE.calculate({
      history: 1, ecg: 1, age: 1, risk_factors: 1, troponin: 1,
    });
    expect(result.score).toBe(5);
    expect(result.risk).toBe('moderate');
  });

  it('classifies high risk (7-10)', () => {
    const result = HEART_SCORE.calculate({
      history: 2, ecg: 2, age: 2, risk_factors: 2, troponin: 2,
    });
    expect(result.score).toBe(10);
    expect(result.risk).toBe('high');
  });
});

describe('qSOFA', () => {
  it('negative when < 2 criteria', () => {
    const result = QSOFA_SCORE.calculate({
      respiratory_rate_high: 1, altered_mentation: 0, systolic_bp_low: 0,
    });
    expect(result.score).toBe(1);
    expect(result.risk).toBe('low');
  });

  it('positive when >= 2 criteria', () => {
    const result = QSOFA_SCORE.calculate({
      respiratory_rate_high: 1, altered_mentation: 1, systolic_bp_low: 0,
    });
    expect(result.score).toBe(2);
    expect(result.risk).toBe('high');
  });
});
```

## Checklist

- [ ] Scoring engine with pure calculation logic (`lib/clinical-scores/`)
- [ ] Unit tests for all risk thresholds and edge cases
- [ ] FHIR Questionnaire definitions (`lib/questionnaires/clinical-scores.ts`)
- [ ] FHIR Observation mapping for score persistence
- [ ] LOINC codes assigned where available
- [ ] UI screen for score selection and result display
- [ ] Score results linked to source QuestionnaireResponse via `derivedFrom`
- [ ] Cancellation tokens in all async effects
- [ ] Data accessed via `useStandard()` only

## Extending to New Scores

To add a new clinical score:

1. Create `lib/clinical-scores/<score-name>.ts` implementing `ClinicalScoreDefinition`
2. Add FHIR Questionnaire in `lib/questionnaires/clinical-scores.ts` using `QuestionnaireBuilder`
3. Register in `lib/clinical-scores/index.ts`
4. Look up LOINC code at https://loinc.org
5. Add unit tests covering every risk threshold
6. Score is automatically available in the UI through the score registry
