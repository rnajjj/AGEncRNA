from django import template

register = template.Library()


@register.filter
def scientific(value):
    return "—" if value is None or value == "" else format(float(value), ".3g")


@register.filter
def signed_number(value):
    return format(float(value), "+.4g")


@register.filter
def unit_label(value):
    return "Whole PBMC" if value == "Whole_PBMC" else value
