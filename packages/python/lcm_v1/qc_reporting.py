"""Explain frozen QC outcomes without computing or changing any QC metric."""


class QCInputError(ValueError):
    def __init__(self, message, reason_code):
        super().__init__(message)
        self.reason_code = reason_code


def signal_reporting(profile, view, verified, mode, raw_reason, uploaded_control_background=False):
    """Report evidence separately from implementation support; never infer sham absence."""
    paired = bool(profile.get('paired'))
    evidence = 'not_assessed' if paired else 'not_applicable'
    support = 'control_only_bootstrap' if uploaded_control_background else 'historical_frozen_policy' if paired else 'existing_frozen_method'
    if not verified:
        code, text = 'biological_design_unverified', 'Biological units or treatment/control mapping are not verified.'
    elif mode == 'matched':
        code, text = 'pair_specific_denominator', 'Shared-panel QC has a partner-specific denominator; global signal QC is unknown.'
    elif profile.get('summary_only') or not view or view.get('z') is None:
        code, text = 'sample_level_evidence_unavailable', 'Sample-level evidence for this fingerprint is unavailable.'
    elif not isinstance(profile.get('nq'), int) or not isinstance(profile.get('nc'), int) or min(profile['nq'], profile['nc']) < 2:
        code, text = 'insufficient_biological_replicates', 'At least two verified biological units per arm are required by the frozen QC procedure.'
    elif paired and not uploaded_control_background:
        code, text = 'historical_paired_signal_unknown', 'Historical signal QC: unknown.'
    elif uploaded_control_background:
        code, text = 'control_background_bootstrap', 'Control-background bootstrap.'
    else:
        code, text = 'frozen_control_bootstrap', raw_reason
    return dict(reason_code=code, reason=text, raw_procedure_reason=raw_reason,
                paired_background_evidence=evidence, signal_background='control_only' if uploaded_control_background else 'historical_policy', paired_signal_method=support)
