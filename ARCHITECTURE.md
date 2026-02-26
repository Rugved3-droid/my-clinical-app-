# Architecture Overview

A comprehensive architectural reference for contributors to the SpeziVibe clinical app.

## Stack

- **Runtime**: React Native + Expo 54
- **Language**: TypeScript (strict)
- **Routing**: Expo Router (file-based)
- **Forms**: Formik + Yup, FHIR QuestionnaireBuilder
- **Backend**: Medplum FHIR R4 server
- **Auth**: Medplum OAuth2 / InMemoryAccountService (dev)

## Provider Hierarchy

Order is enforced — do not rearrange:

```
ErrorBoundary
  └─ ThemeProvider
       └─ StandardProvider          ← backend + scheduler + accountService
            └─ SchedulerContext     ← nested inside StandardProvider
                 └─ AccountProvider ← auth state (signedIn, user)
                      └─ RootLayoutNav ← Stack navigator + auth guards
```

`StandardProvider` (`lib/services/standard-context.tsx`) is the central orchestrator:
1. Initializes backend (Medplum or local) via `BackendFactory`
2. Creates a `Scheduler` instance for task/outcome management
3. Syncs scheduler state bidirectionally with Medplum on auth changes
4. Exposes everything via `useStandard()` — the **only** way to access services

## Package Structure (monorepo)

```
packages/
  account/        Auth only: login, register, logout, profile
  medplum/        FHIR data: Tasks, Observations, Consent, QuestionnaireResponses
  questionnaire/  FHIR R4 Questionnaire renderer + QuestionnaireBuilder
  scheduler/      Task scheduling, recurrence, completion tracking
  chat/           LLM-powered chat (OpenAI, Claude, Gemini)
  onboarding/     Consent, welcome flow, feature showcase
```

| Package | Key Exports |
|---------|-------------|
| `@spezivibe/account` | `AccountProvider`, `useAccount`, `InMemoryAccountService`, `User`, `PersonName` |
| `@spezivibe/medplum` | `MedplumBackend`, `MedplumAccountService`, FHIR mapping utilities |
| `@spezivibe/questionnaire` | `QuestionnaireForm`, `QuestionnaireBuilder`, question type components |
| `@spezivibe/scheduler` | `Scheduler`, `SchedulerProvider`, `ScheduleView`, `useScheduler` |
| `@spezivibe/chat` | `ChatView`, `MessageBubble`, `streamChatCompletion` |
| `@spezivibe/onboarding` | `ConsentService`, onboarding components |

## Screen Structure (Expo Router)

```
app/
  _layout.tsx                  Root: providers + auth guards
  (onboarding)/                Welcome, sign-in, register, consent, features
    welcome.tsx
    features.tsx
    consent.tsx
    register.tsx
    sign-in.tsx
    forgot-password.tsx
  (tabs)/                      Main app tabs
    index.tsx                  Home
    explore.tsx                Explore
    contacts.tsx               Contacts
    chat.tsx                   AI Chat
    schedule.tsx               Task Scheduler
  (account)/                   Profile management
    edit-profile.tsx
    change-password.tsx
  questionnaire/[id].tsx       Dynamic questionnaire (modal)
  modal.tsx                    Generic modal
```

## Data Flow

```
UI Component
  → useStandard() hook
  → BackendService interface (getTasks, createOutcome, saveQuestionnaireResponse...)
  → MedplumBackend (FHIR mapping layer)
  → Medplum FHIR Server (Patient, Task, Observation, Consent, QuestionnaireResponse)
```

## Service Layer

### Strict Separation

| Service | Responsibility | Anti-pattern |
|---------|---------------|--------------|
| `AccountService` | Auth only: login, register, logout, profile | Adding data methods here |
| `BackendService` | Data only: tasks, outcomes, questionnaires, consent | Adding auth methods here |

### BackendService Interface

Key methods exposed through `useStandard().backend`:
- `initialize()` / `setUserId()`
- `getTasks()` / `createTask()` / `updateTask()` / `deleteTask()`
- `getOutcomes()` / `createOutcome()`
- `saveQuestionnaireResponse()` / `getQuestionnaireResponses()`
- `saveConsent()` / `getConsent()` / `hasConsented()`
- `loadSchedulerState()` / `saveSchedulerState()`

## FHIR Integration

### Resource Mapping

| App Type | FHIR Resource | Mapping File |
|----------|---------------|--------------|
| User | Patient | `packages/medplum/src/utils/fhir-mapping.ts` |
| Task | Task | `packages/medplum/src/utils/fhir-mapping.ts` |
| Outcome | Observation | `packages/medplum/src/utils/fhir-mapping.ts` |
| Consent | Consent | `packages/medplum/src/utils/fhir-mapping.ts` |
| Questionnaire | Questionnaire (native FHIR R4) | `packages/questionnaire/` |
| Survey Response | QuestionnaireResponse | `packages/medplum/src/services/medplum-backend.ts` |

### Code Systems

```
http://spezivibe.com/fhir/CodeSystem/task-type        Task categories
http://spezivibe.com/fhir/identifier/task-id           Task identifiers
http://spezivibe.com/fhir/identifier/outcome-id        Outcome identifiers
http://spezivibe.com/fhir/CodeSystem/task-input-type   Task input types
```

### QuestionnaireBuilder

Fluent API for constructing FHIR R4 Questionnaires:

```typescript
import { QuestionnaireBuilder } from '@spezivibe/questionnaire';

const q = new QuestionnaireBuilder('my-assessment')
  .title('My Assessment')
  .addInteger('score', 'Rate 1-10', { required: true, min: 1, max: 10 })
  .addChoice('category', 'Select one', {
    required: true,
    answerOption: [
      { value: 'a', display: 'Option A' },
      { value: 'b', display: 'Option B' },
    ],
  })
  .addBoolean('flag', 'Yes or no?', { required: true })
  .build();
```

Supports: boolean, string, text, integer, decimal, date, dateTime, time, choice, slider, display, group — with `enableWhen` conditional logic.

## Architectural Patterns

| Pattern | Implementation | Purpose |
|---------|---------------|---------|
| Provider | StandardProvider, AccountProvider | Global state with memoization |
| Factory | BackendFactory | Backend selection from config |
| Builder | QuestionnaireBuilder | Fluent questionnaire construction |
| Hook | useStandard(), useAccount(), useScheduler() | Service access from components |
| Adapter | FHIR mappings (taskToFhirTask, etc.) | App ↔ FHIR type conversion |
| Cancellation Token | `let cancelled = false` in effects | Async cleanup |
| Auth Guard | useProtectedRoute() | Declarative route protection |

## Adding New Features

### New Screen (Tab)

1. Create `app/(tabs)/feature.tsx`
2. Register in `app/(tabs)/_layout.tsx` as `<Tabs.Screen name="feature" />`
3. Access data via `useStandard()`, auth via `useAccount()`

### New Screen (Stack)

1. Create `app/feature/index.tsx` with `<Stack />` layout
2. Register in `app/_layout.tsx` as `<Stack.Screen name="feature" />`

### New Questionnaire

1. Define in `lib/questionnaires/` using `QuestionnaireBuilder`
2. Add to exports in `lib/questionnaires/index.ts`
3. Launch via `router.push({ pathname: '/questionnaire/[id]', params: { id } })`

### New Backend Method

1. Add to `BackendService` interface in `lib/services/types.ts`
2. Implement in `MedplumBackend` (`packages/medplum/src/services/medplum-backend.ts`)
3. Implement in `LocalStorageBackend` (`lib/services/backends/local-storage.ts`)
4. Add FHIR mapping if needed (`packages/medplum/src/utils/fhir-mapping.ts`)

### New Claude Code Command

1. Create `.claude/commands/command-name.md` following existing patterns
2. Register in `.claude/commands/README.md`
3. Add to CLAUDE.md agent tables

## Critical Rules

1. **Always use Standard** — access data via `useStandard()`, never import backends directly
2. **AccountService = auth only** — login, register, logout, profile
3. **BackendService = data only** — tasks, outcomes, questionnaires
4. **Cancellation tokens** — every async effect needs `let cancelled = false`
5. **Memoize context values** — always `useMemo` for provider values
6. **Declarative auth guards** — use `<Redirect href="..." />`, not `router.replace()`
