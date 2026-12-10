"""Read-only, current-database summaries for the atlas and project pages."""

from collections import defaultdict
import csv
from pathlib import Path
import re

from django.db.models import Count

from .models import Expression, SingleCellData
from .candidate_views import public_candidates


# Feature count from the final curated Seurat object, not the expression tables.
CURATED_GENE_COUNT = 43459
SOURCE_MAP = (Path(__file__).resolve().parents[2] / "data" / "website_exports"
              / "2026-09-23_v1" / "mappings" / "sample_sources.csv")
NUMERIC_AGE = r"^[0-9]+([.][0-9]+)?$"


def _label(value):
    return str(value).strip() if value is not None and str(value).strip() else "Unknown"


def _age_range(low, high):
    if low is None:
        return "Unknown"
    return f"{low:g}" if low == high else f"{low:g}\u2013{high:g}"


def _distribution(rows, field):
    groups = {}
    for row in rows:
        group = groups.setdefault(_label(row[field]), {'count': 0, 'donors': set()})
        group['count'] += row['count']
        group['donors'].add(row['personid'])
    return [dict(label=label, count=group['count'], donor_count=len(group['donors']))
            for label, group in sorted(groups.items())]


def atlas_context(person_id=None, *, include_groups=False):
    """Return ``atlas`` and ``candidate_stats`` template context; never cache counts.

    Passing a donor ID restricts cell/demographic counts to that donor. Candidate
    counts describe the complete imported candidate module, not donor-level tests.
    Distribution counts are cells; donor_count is distinct donors per category.
    """
    cells = SingleCellData.objects.all()
    if person_id is not None:
        cells = cells.filter(personid=person_id)
    # One grouped scan returns ~1,200 rows for the full cohort. Derive all
    # summaries from this same result rather than repeatedly scanning 607k cells.
    rows = list(cells.values('personid', 'age', 'gender', 'sample_source',
                            'sample_id', 'age_group', 'cell_type')
                .annotate(count=Count('pk')).order_by())
    ages = [float(row['age']) for row in rows if re.fullmatch(NUMERIC_AGE, row['age'])]
    atlas = dict(cell_count=sum(row['count'] for row in rows),
                 donor_count=len({row['personid'] for row in rows}),
                 study_count=len({row['sample_source'] for row in rows}),
                 cell_group_count=len({row['cell_type'] for row in rows}),
                 age_min=min(ages, default=None), age_max=max(ages, default=None))
    atlas.update(
        age_range=_age_range(atlas["age_min"], atlas["age_max"]),
        gender_counts=_distribution(rows, "gender"),
        cell_type_counts=_distribution(rows, "cell_type"),
        age_group_counts=_distribution(rows, "age_group"),
        gene_count=CURATED_GENE_COUNT,
        gene_count_source="Features in the final curated Seurat object",
    )
    atlas['sample_sources'] = sorted({row['sample_source'] for row in rows})
    atlas['age_group_counts'].sort(key=lambda row: int(re.sub(r'\D', '', row['label']) or '999'))
    candidates = public_candidates()
    atlas.update(candidates.aggregate(
        candidate_count=Count("pk"), candidate_gene_count=Count("gene", distinct=True),
        analysis_unit_count=Count("analysis_unit", distinct=True),
    ))
    candidate_stats = list(candidates.values("analysis_unit", "direction", "ncrna_biotype")
                           .annotate(count=Count("pk"))
                           .order_by("analysis_unit", "direction", "ncrna_biotype"))
    context = {"atlas": atlas, "candidate_stats": candidate_stats,
               "expression_available": Expression.objects.exists()}
    if include_groups:
        context['_cell_groups'] = rows
    return context


def catalog_context():
    """Group actual imported donors by source; CSV adds source provenance only."""
    context = atlas_context(include_groups=True)
    provenance = {}
    if SOURCE_MAP.is_file():
        with SOURCE_MAP.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                provenance[row["sample_source"]] = row["provenance"]
    projects = {}
    donor_groups = defaultdict(dict)
    rows = context.pop('_cell_groups')
    for row in sorted(rows, key=lambda row: (row['sample_source'], row['personid'])):
        source = _label(row["sample_source"])
        person_id = row["personid"]
        project = projects.setdefault(source, {
            "source": source, "cell_count": 0, "donors": [],
            "source_url": f"https://www.ncbi.nlm.nih.gov/bioproject/{source}/"
            if re.fullmatch(r"PRJ[A-Z]+[0-9]+", source) else "",
            "provenance": provenance.get(source, ""),
        })
        donor = donor_groups[source].setdefault(person_id, {
            "person_id": person_id, "cell_count": 0,
            "genders": set(), "ages": set(), "samples": set(),
        })
        project["cell_count"] += row["count"]
        donor["cell_count"] += row["count"]
        donor["genders"].add(_label(row["gender"]))
        donor["ages"].add(_label(row["age"]))
        donor["samples"].add(_label(row["sample_id"]))
    for source, project in projects.items():
        for donor in donor_groups[source].values():
            donor["gender"] = ", ".join(sorted(donor.pop("genders")))
            donor["age"] = ", ".join(sorted(donor.pop("ages"), key=lambda age:
                (0, float(age)) if re.fullmatch(NUMERIC_AGE, age) else (1, age)))
            donor["sample_ids"] = ", ".join(sorted(donor.pop("samples")))
            project["donors"].append(donor)
        project["donor_count"] = len(project["donors"])
    context.update(projects=list(projects.values()), active_nav="catalog")
    return context
