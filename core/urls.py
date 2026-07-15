from django.urls import path
from . import views

urlpatterns = [
    # Pages
    path("",                views.index,          name="index"),
    path("loading/",        views.loading,        name="loading"),
    path("search/",         views.search,         name="search"),
    path("compare/",        views.compare,        name="compare"),
    path("batch/",          views.batch,          name="batch"),
    path("watchlist/",      views.watchlist_view, name="watchlist"),
    path("about/",          views.about,          name="about"),
    # Actions
    path("history/clear/",   views.clear_history,   name="clear_history"),
    path("watchlist/add/",   views.watchlist_add,   name="watchlist_add"),
    path("watchlist/remove/",views.watchlist_remove,name="watchlist_remove"),
    path("cache/",           views.cache_clear_view,name="cache"),
    # API & exports
    path("api/search/",     views.api_search,      name="api_search"),
    path("api/batch/",      views.api_batch,       name="api_batch"),
    path("export/csv/",     views.export_csv,      name="export_csv"),
    path("export/json/",    views.export_json,     name="export_json"),
    path("export/batch-csv/", views.export_batch_csv, name="export_batch_csv"),
]
