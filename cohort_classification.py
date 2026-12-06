"""Read one top call per ROBIN methylation classifier and retain vote evidence."""
import csv
import math
import json
from cohort import votes

FILES = {'nanodx_scores.csv': 'NanoDX', 'pannanodx_scores.csv': 'PanNanoDX',
         'sturgeon_scores.csv': 'Sturgeon', 'random_forest_scores.csv': 'Random forest'}
METADATA = {'timestamp', 'number_probes', 'time', 'index', 'sample', 'sample_id'}


def classify(directory, digest):
    records, sources, errors = [], [], []
    for path in sorted(directory.iterdir()):
        caller = FILES.get(path.name.lower())
        if caller is None or not path.is_file():
            continue
        if any(s['classifier'] == caller for s in sources):
            raise ValueError(f'Ambiguous duplicate classifier files for {caller}: {directory}')
        sources.append(dict(classifier=caller, path=str(path), sha256=digest(path)))
        with path.open(newline='') as handle:
            rows = list(csv.DictReader(handle))
        # Use the most complete/latest available prediction, not the historical peak score.
        def numeric(value):
            try:
                x = float(value)
                return x if math.isfinite(x) else -1
            except (ValueError, TypeError):
                return -1
        if not rows:
            errors.append(f'{path.name}: empty classifier output')
            continue
        idx, row = max(enumerate(rows, 2), key=lambda item: (
            numeric(item[1].get('number_probes')), numeric(item[1].get('timestamp')), item[0]))
        scores = []
        for label, value in row.items():
            if not label or label.lower() in METADATA or label.lower().startswith('unnamed:'):
                continue
            score = numeric(value)
            if score >= 0:
                scores.append((label, score))
        if not scores:
            errors.append(f'{path.name}: no valid class scores')
            continue
        best = max(score for _, score in scores)
        winners = [label for label, score in scores if score == best]
        if len(winners) != 1:
            errors.append(f'{path.name}: tied top scores; caller excluded')
            continue
        records.append(dict(classifier=caller, top_class=winners[0], score=best,
            number_probes=row.get('number_probes', ''), result_time_utc=row.get('timestamp', ''),
            source_file=str(path), source_row=str(idx)))
    group, agreeing, total, evidence = votes(records)
    return dict(classification=group, majority_votes=agreeing, classifiers_available=total,
                evidence=json.loads(evidence), sources=sources, errors=errors,
                method='highest score per caller at most probes/latest prediction; strict majority of valid callers')
