package db

import (
	"database/sql"
	"errors"
	"path/filepath"
	"strings"
	"sync"

	"github.com/antonybholmes/go-genome"
	"github.com/antonybholmes/go-genome/gtfsqlite"
	"github.com/antonybholmes/go-genome/gtftabix"
	"github.com/antonybholmes/go-sys"
	"github.com/antonybholmes/go-sys/db"
	"github.com/antonybholmes/go-sys/log"
	webquery "github.com/antonybholmes/go-web/query"
)

type (
	GenomeDB struct {
		db   *sql.DB
		dir  string
		path string
	}
)

var (
	instance *GenomeDB
	once     sync.Once
)

const (
	GenomesSQL = `SELECT DISTINCT
		g.id,
		g.public_id,
		g.name
		FROM genomes g
		ORDER BY g.name`

	AssembliesSql = `SELECT
		a.id,
		a.public_id,
		a.name
		FROM assemblies a
		JOIN genomes g ON asm.genome_id = g.id
		WHERE g.public_id = :genome OR LOWER(g.name) = :genome
		ORDER BY a.name`

	// AnnotationsSql = `SELECT DISTINCT
	// 	a.id,
	// 	a.public_id,
	// 	g.name AS genome,
	// 	asm.name AS assembly,
	// 	at.name AS type,
	// 	a.name,
	// 	a.url,
	// 	FROM annotations a
	// 	JOIN assemblies asm ON a.assembly_id = asm.id
	// 	JOIN genomes g ON asm.genome_id = g.id
	// 	JOIN annotation_types at ON a.annotation_type_id = at.id
	// 	JOIN assembly_aliases aa ON asm.id = aa.assembly_id
	// 	WHERE
	// 		(a.public_id = :id OR LOWER(aa.name) = LOWER(:id))
	// 	ORDER BY a.name`

	GtfsSql = `SELECT
		a.id,
		a.public_id,
		g.name AS genome,
		asm.name AS assembly,
		at.name AS type,
		a.name as name,
		a.url
		FROM annotations a
		JOIN assemblies asm ON a.assembly_id = asm.id
		JOIN genomes g ON asm.genome_id = g.id
		JOIN annotation_types at ON a.annotation_type_id = at.id
		WHERE LOWER(at.name) = 'gtf'
		ORDER BY asm.id`

	AnnotationsFromIdSql = `SELECT DISTINCT
		a.id,
		a.public_id,
		g.name AS genome,
		asm.name AS assembly,
		at.name AS type,
		a.name,
		a.url
		FROM annotations a
		JOIN assemblies asm ON a.assembly_id = asm.id
		JOIN genomes g ON asm.genome_id = g.id
		JOIN annotation_types at ON a.annotation_type_id = at.id
		JOIN assembly_aliases aa ON asm.id = aa.assembly_id
		WHERE
			a.public_id = :id OR LOWER(aa.name) = LOWER(:id)`

	AnnotationsByTypeSql = `SELECT DISTINCT
		a.id,
		a.public_id,
		g.name AS genome,
		asm.name AS assembly,
		at.name AS type,
		a.name,
		a.url
		FROM annotations a
		JOIN assemblies asm ON a.assembly_id = asm.id
		JOIN genomes g ON asm.genome_id = g.id
		JOIN annotation_types at ON a.annotation_type_id = at.id
		JOIN assembly_aliases aa ON asm.id = aa.assembly_id
		WHERE
			LOWER(at.name) = :type
			AND (asm.public_id = :assembly OR LOWER(aa.name) = LOWER(:assembly))
		ORDER BY a.id DESC`
)

func Init(path string) {
	once.Do(func() {
		dir := filepath.Dir(path)

		instance = &GenomeDB{dir: dir, path: path, db: sys.Must(sql.Open(db.Sqlite3DB, path+db.SqliteReadOnlySuffix))}
	})
}

func Genomes() ([]*db.Entity, error) {

	genomes := make([]*db.Entity, 0, 10)

	rows, err := instance.db.Query(GenomesSQL)

	if err != nil {
		return nil, err
	}

	defer rows.Close()

	for rows.Next() {
		var genome db.Entity

		if err := rows.Scan(&genome.ID, &genome.PublicID, &genome.Name); err != nil {
			return nil, err
		}

		genomes = append(genomes, &genome)
	}

	if err := rows.Err(); err != nil {
		return nil, err
	}

	return genomes, nil
}

func Assemblies(genome string) ([]*db.Entity, error) {

	assemblies := make([]*db.Entity, 0, 10)

	genome, err := webquery.ValidateLowerCaseValue(genome)
	if err != nil {
		return nil, err
	}

	rows, err := instance.db.Query(AssembliesSql, sql.Named("genome", genome))

	if err != nil {
		return nil, err
	}

	defer rows.Close()

	for rows.Next() {
		var assembly db.Entity

		if err := rows.Scan(&assembly.ID, &assembly.PublicID, &assembly.Name); err != nil {
			return nil, err
		}

		assemblies = append(assemblies, &assembly)
	}

	if err := rows.Err(); err != nil {
		return nil, err
	}

	return assemblies, nil
}

func Annotation(id string) (*genome.Annotation, error) {

	namedArgs := []any{
		sql.Named("id", strings.ToLower(id)),
	}

	var annotation genome.Annotation

	if err := instance.db.QueryRow(AnnotationsFromIdSql, namedArgs...).Scan(
		&annotation.Id,
		&annotation.PublicId,
		&annotation.Genome,
		&annotation.Assembly,
		&annotation.Type,
		&annotation.Name,
		&annotation.Url); err != nil {
		return nil, err
	}

	return &annotation, nil
}

// For a given assembly and type, e.g. gtf, return all the associated
// annotation dbs
func Annotations(assembly string, annotationType string) ([]*genome.Annotation, error) {

	namedArgs := []any{
		sql.Named("assembly", strings.ToLower(assembly)),
		sql.Named("type", strings.ToLower(annotationType)),
	}

	datasetRows, err := instance.db.Query(AnnotationsByTypeSql, namedArgs...)

	if err != nil {
		return nil, err
	}

	defer datasetRows.Close()

	ret := make([]*genome.Annotation, 0, 10)

	for datasetRows.Next() {
		var annotation genome.Annotation

		if err := datasetRows.Scan(
			&annotation.Id,
			&annotation.PublicId,
			&annotation.Genome,
			&annotation.Assembly,
			&annotation.Type,
			&annotation.Name,
			&annotation.Url); err != nil {
			return nil, err
		}

		ret = append(ret, &annotation)
	}

	if err := datasetRows.Err(); err != nil {
		return nil, err
	}

	return ret, nil
}

// Lookup a db using its public id
func GtfFromId(id string) (genome.GtfDB, error) {
	//_, ok := cache.cacheMap[assembly]

	annotation, err := Annotation(id)

	if err != nil {
		log.Debug().Msgf("Error loading annotation for id: %s, err: %s", id, err)
		return nil, err
	}

	log.Debug().Msgf("Loading GTF for annotation: %s", annotation.PublicId)

	if strings.HasSuffix(annotation.Url, ".db") {
		return gtfsqlite.NewGtfSqliteDB(instance.dir, annotation), nil
	} else if strings.Contains(annotation.Url, "gtf") || strings.HasSuffix(annotation.Url, ".gtf") {
		return gtftabix.NewGtfTabixDB(instance.dir, annotation), nil
	} else {
		return nil, errors.New("unsupported annotation URL: " + annotation.Url)
	}

}

// From the genome central db, look for the latest GTF annotation for the given assembly
func GtfFromAssembly(assembly string) (genome.GtfDB, error) {
	//_, ok := cache.cacheMap[assembly]

	annotations, err := Annotations(assembly, "gtf")

	if err != nil {
		return nil, err
	}

	if len(annotations) == 0 {
		return nil, errors.New("no GTF annotations found for assembly " + assembly)
	}

	// use the first annotation
	annotation := annotations[0]

	//if !ok {
	//db := NewGeneDB(assembly, filepath.Join(cache.dir, fmt.Sprintf("%s.db", assembly)))
	db := gtfsqlite.NewGtfSqliteDB(instance.dir, annotation) //   cache.dbCreator(assembly, cache.dir) //filepath.Join(cache.dir, fmt.Sprintf("gtf_%s.db", assembly)))

	//cache.cacheMap[assembly] = db
	//}

	return db, nil //cache.cacheMap[assembly], nil
}

func Gtfs() ([]*genome.Annotation, error) {

	rows, err := instance.db.Query(GtfsSql)

	if err != nil {
		return nil, err
	}

	defer rows.Close()

	ret := make([]*genome.Annotation, 0, 10)

	for rows.Next() {
		var annotation genome.Annotation

		if err := rows.Scan(
			&annotation.Id,
			&annotation.PublicId,
			&annotation.Genome,
			&annotation.Assembly,
			&annotation.Type,
			&annotation.Name,
			&annotation.Url); err != nil {
			return nil, err
		}

		ret = append(ret, &annotation)
	}

	if err := rows.Err(); err != nil {
		return nil, err
	}

	return ret, nil
}
