from dataclasses import dataclass, field
import os
from typing import Any, Dict, List, Optional

import numpy
import pandas


def normalize_run_ids(values):
    normalized = []
    seen = set()
    for value in values:
        if value is None:
            continue
        run_id = str(value).strip()
        if run_id == '':
            continue
        if run_id in seen:
            continue
        seen.add(run_id)
        normalized.append(run_id)
    return normalized


def align_metadata_to_counts(counts_df, metadata_df):
    """Validate and align one unambiguous metadata row per count column."""
    if 'run' not in metadata_df.columns:
        raise ValueError('Missing required metadata column: run')
    count_run_ids = [str(run_id).strip() for run_id in counts_df.columns]
    if any(run_id == '' for run_id in count_run_ids):
        raise ValueError('Count table contains an empty run ID.')
    if len(set(count_run_ids)) != len(count_run_ids):
        raise ValueError('Count table contains duplicate run IDs.')
    metadata = metadata_df.copy()
    metadata.loc[:, 'run'] = metadata.loc[:, 'run'].fillna('').astype(str).str.strip()
    duplicate_runs = (
        metadata.loc[metadata['run'] != '', 'run']
        .loc[lambda values: values.duplicated(keep=False)]
        .drop_duplicates()
        .tolist()
    )
    if duplicate_runs:
        raise ValueError('Metadata contains duplicate run IDs: {}'.format(', '.join(duplicate_runs)))
    metadata_by_run = metadata.loc[metadata['run'] != '', :].set_index('run', drop=False)
    missing_runs = [run_id for run_id in count_run_ids if run_id not in metadata_by_run.index]
    if missing_runs:
        raise ValueError('Metadata is missing rows for runs: {}'.format(', '.join(missing_runs)))
    return metadata_by_run.loc[count_run_ids, :].reset_index(drop=True)


@dataclass
class BatchEffectResult:
    backend: str
    method: str
    skip_reason: str = ''
    stable: Optional[bool] = None
    corrected_run_ids: List[str] = field(default_factory=list)
    uncorrected_run_ids: List[str] = field(default_factory=list)
    resolved_sva_nsv: Optional[int] = None
    resolved_sva_B: Optional[int] = None
    sva_input_scale: Optional[str] = None
    sva_preclip_negative_count: Optional[int] = None
    resolved_ruv_k: Optional[int] = None
    resolved_ruv_controls: Optional[int] = None
    ruv_residual_method: Optional[str] = None
    ruv_pvalue_method: Optional[str] = None
    ruv_fallback_used: Optional[bool] = None
    ruv_fallback_reason: Optional[str] = None
    ruv_nb_fallback_genes: Optional[int] = None
    ruv_anova_failure_genes: Optional[int] = None
    group_model_used: Optional[bool] = None
    group_fallback_used: Optional[bool] = None
    group_error_message: Optional[str] = None
    resolved_latent_k: Optional[int] = None
    latent_family: Optional[str] = None
    latent_iterations: Optional[int] = None
    latent_objective: Optional[float] = None
    negative_values_before_clip: Optional[int] = None
    negative_values_after_clip: Optional[int] = None
    extra: Dict[str, Any] = field(default_factory=dict)

    def to_jsonable(self):
        payload = {
            'backend': self.backend,
            'method': self.method,
            'skip_reason': self.skip_reason,
            'stable': self.stable,
            'corrected_run_ids': normalize_run_ids(self.corrected_run_ids),
            'uncorrected_run_ids': normalize_run_ids(self.uncorrected_run_ids),
            'resolved_sva_nsv': self.resolved_sva_nsv,
            'resolved_sva_B': self.resolved_sva_B,
            'sva_input_scale': self.sva_input_scale,
            'sva_preclip_negative_count': self.sva_preclip_negative_count,
            'resolved_ruv_k': self.resolved_ruv_k,
            'resolved_ruv_controls': self.resolved_ruv_controls,
            'ruv_residual_method': self.ruv_residual_method,
            'ruv_pvalue_method': self.ruv_pvalue_method,
            'ruv_fallback_used': self.ruv_fallback_used,
            'ruv_fallback_reason': self.ruv_fallback_reason,
            'ruv_nb_fallback_genes': self.ruv_nb_fallback_genes,
            'ruv_anova_failure_genes': self.ruv_anova_failure_genes,
            'group_model_used': self.group_model_used,
            'group_fallback_used': self.group_fallback_used,
            'group_error_message': self.group_error_message,
            'resolved_latent_k': self.resolved_latent_k,
            'latent_family': self.latent_family,
            'latent_iterations': self.latent_iterations,
            'latent_objective': self.latent_objective,
            'negative_values_before_clip': self.negative_values_before_clip,
            'negative_values_after_clip': self.negative_values_after_clip,
        }
        payload.update(self.extra)
        return payload


def initialize_batch_info(run_ids=(), batch_effect_alg='no'):
    normalized_runs = normalize_run_ids(run_ids)
    return {
        'batch_effect_alg_requested': str(batch_effect_alg),
        'batch_effect_alg_applied': str(batch_effect_alg),
        'corrected_runs': [],
        'uncorrected_runs': normalized_runs,
        'resolved_sva_nsv': None,
        'resolved_sva_B': None,
        'sva_input_scale': None,
        'sva_preclip_negative_count': None,
        'sva_estimation_method': None,
        'sva_stable': None,
        'resolved_ruv_k': None,
        'resolved_ruv_controls': None,
        'ruv_residual_method': None,
        'ruv_pvalue_method': None,
        'ruv_fallback_used': None,
        'ruv_fallback_reason': None,
        'ruv_nb_fallback_genes': None,
        'ruv_anova_failure_genes': None,
        'group_model_used': None,
        'group_fallback_used': None,
        'group_error_message': None,
        'ruv_baseline_score': None,
        'ruv_selected_score': None,
        'ruv_selected_penalized_score': None,
        'ruv_penalty': None,
        'resolved_latent_k': None,
        'latent_family': None,
        'latent_iterations': None,
        'latent_objective': None,
        'latent_converged': None,
        'skip_reason': 'not_run',
        'schema_version': 2,
        'status': 'not_needed',
        'batch_failure_policy': 'skip',
    }


def _batch_info_to_mapping(batch_info):
    if isinstance(batch_info, BatchEffectResult):
        return batch_info.to_jsonable()
    return dict(batch_info)


def _batch_info_value(batch_info, *keys, default=None):
    mapping = _batch_info_to_mapping(batch_info)
    for key in keys:
        if key in mapping:
            value = mapping[key]
            if value is not None:
                return value
    return default


def _summary_scalar(value):
    return numpy.nan if value is None else value


def annotate_metadata_with_batch_info(metadata_df, batch_info, run_column='run'):
    if run_column not in metadata_df.columns:
        raise ValueError('Missing required metadata column: {}'.format(run_column))
    annotated = metadata_df.copy()
    if annotated.shape[0] == 0:
        annotated.loc[:, 'batch_corrected'] = pandas.Series(dtype=object)
        annotated.loc[:, 'batch_alg_used'] = pandas.Series(dtype=object)
        return annotated
    corrected_runs = normalize_run_ids(
        _batch_info_value(batch_info, 'corrected_runs', 'corrected_run_ids', default=[])
    )
    used_alg = str(
        _batch_info_value(
            batch_info,
            'batch_effect_alg_applied',
            'method',
            default='no',
        )
    ).strip()
    if used_alg == '':
        used_alg = 'no'
    run_values = annotated.loc[:, run_column].astype(str)
    is_corrected = run_values.isin(corrected_runs)
    annotated.loc[:, 'batch_corrected'] = numpy.where(is_corrected, 'yes', 'no')
    annotated.loc[:, 'batch_alg_used'] = numpy.where(is_corrected, used_alg, 'no')
    status = _batch_info_value(batch_info, 'status', default='not_needed')
    annotated.loc[:, 'batch_status'] = numpy.where(is_corrected, 'corrected', status)
    annotated.loc[:, 'batch_skip_reason'] = _batch_info_value(batch_info, 'skip_reason', default='')
    return annotated


def build_batch_effect_summary_dataframe(
    batch_info,
    scientific_name,
    random_seed_value=None,
):
    corrected_runs = normalize_run_ids(
        _batch_info_value(batch_info, 'corrected_runs', 'corrected_run_ids', default=[])
    )
    uncorrected_runs = normalize_run_ids(
        _batch_info_value(batch_info, 'uncorrected_runs', 'uncorrected_run_ids', default=[])
    )
    requested_alg = str(
        _batch_info_value(
            batch_info,
            'batch_effect_alg_requested',
            'backend',
            'method',
            default='no',
        )
    )
    applied_alg = str(
        _batch_info_value(
            batch_info,
            'batch_effect_alg_applied',
            'method',
            default=requested_alg,
        )
    )
    if random_seed_value is None:
        random_seed = 'auto'
    else:
        try:
            random_seed = 'auto' if bool(pandas.isna(random_seed_value)) else str(random_seed_value)
        except TypeError:
            random_seed = str(random_seed_value)
    table = pandas.DataFrame(
        [
            {
                'scientific_name': str(scientific_name),
                'batch_effect_alg_requested': requested_alg,
                'batch_effect_alg_applied': applied_alg,
                'random_seed': random_seed,
                'resolved_sva_nsv': _summary_scalar(_batch_info_value(batch_info, 'resolved_sva_nsv')),
                'resolved_sva_B': _summary_scalar(_batch_info_value(batch_info, 'resolved_sva_B')),
                'sva_input_scale': _summary_scalar(_batch_info_value(batch_info, 'sva_input_scale')),
                'sva_preclip_negative_count': _summary_scalar(
                    _batch_info_value(batch_info, 'sva_preclip_negative_count')
                ),
                'sva_estimation_method': _summary_scalar(_batch_info_value(batch_info, 'sva_estimation_method')),
                'sva_stable': _summary_scalar(_batch_info_value(batch_info, 'sva_stable', 'stable')),
                'resolved_ruv_k': _summary_scalar(_batch_info_value(batch_info, 'resolved_ruv_k')),
                'resolved_ruv_controls': _summary_scalar(_batch_info_value(batch_info, 'resolved_ruv_controls')),
                'ruv_residual_method': _summary_scalar(_batch_info_value(batch_info, 'ruv_residual_method')),
                'ruv_pvalue_method': _summary_scalar(_batch_info_value(batch_info, 'ruv_pvalue_method')),
                'ruv_fallback_used': _summary_scalar(_batch_info_value(batch_info, 'ruv_fallback_used')),
                'ruv_fallback_reason': _summary_scalar(_batch_info_value(batch_info, 'ruv_fallback_reason')),
                'ruv_nb_fallback_genes': _summary_scalar(_batch_info_value(batch_info, 'ruv_nb_fallback_genes')),
                'ruv_anova_failure_genes': _summary_scalar(_batch_info_value(batch_info, 'ruv_anova_failure_genes')),
                'group_model_used': _summary_scalar(_batch_info_value(batch_info, 'group_model_used')),
                'group_fallback_used': _summary_scalar(_batch_info_value(batch_info, 'group_fallback_used')),
                'group_error_message': _summary_scalar(_batch_info_value(batch_info, 'group_error_message')),
                'ruv_baseline_score': _summary_scalar(_batch_info_value(batch_info, 'ruv_baseline_score')),
                'ruv_selected_score': _summary_scalar(_batch_info_value(batch_info, 'ruv_selected_score')),
                'ruv_selected_penalized_score': _summary_scalar(_batch_info_value(batch_info, 'ruv_selected_penalized_score')),
                'ruv_penalty': _summary_scalar(_batch_info_value(batch_info, 'ruv_penalty')),
                'resolved_latent_k': _summary_scalar(_batch_info_value(batch_info, 'resolved_latent_k')),
                'latent_family': _summary_scalar(_batch_info_value(batch_info, 'latent_family')),
                'latent_iterations': _summary_scalar(_batch_info_value(batch_info, 'latent_iterations')),
                'latent_objective': _summary_scalar(_batch_info_value(batch_info, 'latent_objective')),
                'latent_converged': _summary_scalar(_batch_info_value(batch_info, 'latent_converged', 'stable')),
                'corrected_run_count': int(len(corrected_runs)),
                'corrected_runs': '|'.join(corrected_runs),
                'uncorrected_run_count': int(len(uncorrected_runs)),
                'uncorrected_runs': '|'.join(uncorrected_runs),
                'skip_reason': _summary_scalar(_batch_info_value(batch_info, 'skip_reason', default='')),
            }
        ]
    )
    for key in ('schema_version', 'status', 'batch_failure_policy', 'design_rank', 'design_residual_df',
                'batch_design_confounded', 'sva_irw_iterations', 'sva_irw_iterations_completed',
                'nsv_selection_stable', 'sva_dropped_svs', 'latent_model', 'latent_weighting',
                'latent_objective_kind', 'k_selection', 'ruv_control_mode', 'qc_matrix_stage',
                'final_matrix_scale'):
        table.loc[:, key] = _summary_scalar(_batch_info_value(batch_info, key))
    operations = _batch_info_value(batch_info, 'postprocessing', default=[])
    table.loc[:, 'postprocessing_changed_cells_sum'] = sum(op['changed_cells'] for op in operations)
    return table


def write_batch_effect_summary_tsv(
    batch_info,
    scientific_name,
    species_tag,
    dir_tsv,
    random_seed_value=None,
):
    os.makedirs(dir_tsv, exist_ok=True)
    summary_df = build_batch_effect_summary_dataframe(
        batch_info=batch_info,
        scientific_name=scientific_name,
        random_seed_value=random_seed_value,
    )
    requested_alg = str(summary_df.loc[0, 'batch_effect_alg_requested'])
    out_path = os.path.join(
        dir_tsv,
        '{}.{}.batch_effect_summary.tsv'.format(species_tag, requested_alg),
    )
    summary_df.to_csv(out_path, sep='\t', index=False)
    # JSON carries the complete contract; TSV remains a compact scalar summary.
    from amalgkit.batch_effect_io import write_backend_summary_json
    payload = _batch_info_to_mapping(batch_info)
    payload['scientific_name'] = str(scientific_name)
    payload['random_seed'] = str(random_seed_value)
    prefix = os.path.join(dir_tsv, '{}.{}'.format(species_tag, requested_alg))
    diagnostics_path = prefix + '.batch_effect_diagnostics.json'
    write_backend_summary_json(payload, diagnostics_path)
    design = payload.get('design', {})
    runs = design.get('design_run_ids', [])
    if runs:
        design_df = pandas.DataFrame(design['design_matrix'], index=runs, columns=design['design_columns'])
        design_df.to_csv(prefix + '.batch_effect_design.tsv', sep='\t', index_label='run')
        for payload_key, suffix in (('factor_values', 'factors'), ('removal_basis', 'removal_basis')):
            values = payload.get(payload_key)
            if values is None:
                values = [[] for _ in runs]
            matrix = pandas.DataFrame(values, index=runs)
            matrix.columns = payload.get('factor_columns', []) if payload_key == 'factor_values' else [
                'removed_{}'.format(i + 1) for i in range(matrix.shape[1])]
            matrix.to_csv(prefix + '.batch_effect_{}.tsv'.format(suffix), sep='\t', index_label='run')
    return {
        'summary_path': out_path,
        'diagnostics_path': diagnostics_path,
        'summary_df': summary_df,
    }


__all__ = [
    'BatchEffectResult',
    'annotate_metadata_with_batch_info',
    'build_batch_effect_summary_dataframe',
    'initialize_batch_info',
    'normalize_run_ids',
    'write_batch_effect_summary_tsv',
]
