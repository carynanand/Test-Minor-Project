from django.db import models

class Gene(models.Model):
    """Represents data from comprehensive_gene_data.csv"""
    symbol = models.CharField(max_length=20, unique=True, db_index=True)
    full_name = models.CharField(max_length=255, blank=True, null=True)
    # Add other metadata fields from your CSV columns here
    
    def __str__(self):
        return self.symbol

class GnomadVariant(models.Model):
    """Represents rows from the gnomAD SQL tables"""
    gene = models.ForeignKey(Gene, on_delete=models.CASCADE, related_name='variants')
    
    # Example fields based on your HIDDEN_COLUMNS list
    chrom = models.CharField(max_length=10)
    pos = models.IntegerField()
    ref = models.TextField()
    alt = models.TextField()
    
    # Feature fields (used in your XGBoost model)
    cadd = models.FloatField(null=True, blank=True)
    revel_max = models.FloatField(null=True, blank=True)
    allele_count = models.IntegerField(null=True, blank=True)
    allele_number = models.IntegerField(null=True, blank=True)
    allele_frequency = models.FloatField(null=True, blank=True)
    
    # Classification
    clinvar_classification = models.CharField(max_length=100, null=True, blank=True)

class GeneTask(models.Model):
    # We map 'symbol' to the 'Symbol' column in your DB
    symbol = models.CharField(max_length=50, db_column='Symbol', primary_key=True)
    gene_name = models.CharField(max_length=255, db_column='Gene Name', blank=True, null=True)
    organism = models.CharField(max_length=100, db_column='Organism', blank=True, null=True)
    gene_type = models.CharField(max_length=50, db_column='Gene Type', blank=True, null=True)
    synonyms = models.TextField(db_column='Synonyms', blank=True, null=True)
    ensembl = models.CharField(max_length=50, db_column='Ensembl', blank=True, null=True)
    hgnc = models.CharField(max_length=50, db_column='HGNC', blank=True, null=True)
    uniprot = models.CharField(max_length=50, db_column='UniProt', blank=True, null=True)

    class Meta:
        managed = False  # Tells Django not to try to create/modify this table
        db_table = 'comprehensive_gene_data'

class DrugMapping(models.Model):
    drug = models.CharField(max_length=100, db_column='Drug', primary_key=True)
    cancer_type = models.CharField(max_length=255, db_column='Cancer Type')
    target_gene = models.CharField(max_length=100, db_column='Target Gene/Pathway')

    class Meta:
        managed = False
        db_table = 'cancer_drug_mapping'