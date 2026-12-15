package routes

import (
	"bytes"
	"encoding/csv"
	"errors"
	"fmt"
	"net/http"
	"strconv"
	"strings"

	"github.com/antonybholmes/go-dna"
	dnaroutes "github.com/antonybholmes/go-dna/routes"
	"github.com/antonybholmes/go-genome"
	"github.com/antonybholmes/go-genome/genomedb"
	"github.com/antonybholmes/go-sys/collections"
	"github.com/antonybholmes/go-sys/log"
	"github.com/antonybholmes/go-web"
	webquery "github.com/antonybholmes/go-web/query"
	"github.com/gin-gonic/gin"
)

// A GeneQuery contains info from query params.
type (
	GeneQuery struct {
		Id string
		//Assembly string
		FeatureTypes collections.Set[genome.FeatureType]
		Database     genome.GtfDB
		Biotype      string // e.g. "protein_coding", "non_coding", etc.
		// only show canonical genes
		Canonical bool
		Promoter  *dna.PromoterRegion
		Format    string
	}

	GenesResp struct {
		Location *dna.Location            `json:"location" msgpack:"location"`
		Features []*genome.GenomicFeature `json:"features" msgpack:"features"`
	}

	AnnotationResponse struct {
		Status int                      `json:"status"`
		Data   []*genome.GeneAnnotation `json:"data"`
	}
)

const (
	// DefaultClosestN is the default number of closest genes to return for the closest gene route.
	DefaultClosestN int = 5

	// MaxClosestN is the maximum number of closest genes to return for the closest gene route.
	// This is to prevent abuse and also to keep response times reasonable.
	MaxClosestN int = 10

	// Max number of locations to annotate in a single request. This is to prevent abuse and also to keep response times reasonable.
	MaxAnnotations int = 100
)

var (
	ErrLocationCannotBeEmpty = errors.New("location cannot be empty")
	ErrSearchTooShort        = errors.New("search too short")

	// genomeNormMap = map[string]string{
	// 	"hg19":   "gencode.v48lift37.basic.grch37",
	// 	"grch37": "gencode.v48lift37.basic.grch37",
	// 	"hg38":   "gencode.v48.basic.grch38",
	// 	"grch38": "gencode.v48.basic.grch38",
	// 	"mm10":   "gencode.vM25.basic.mm10",
	// }
)

func ParseFeatureTypes(c *gin.Context) collections.Set[genome.FeatureType] {

	feature := strings.ToLower(c.Query("feature"))

	switch {
	case strings.Contains(feature, "gene,transcript,exon"):
		return genome.FeatureLevelsAll
	case strings.Contains(feature, "gene,transcript"):
		return genome.FeatureLevelsGeneAndTranscript
	case strings.Contains(feature, "gene,exon"):
		return genome.FeatureLevelsGeneAndExon
	case strings.Contains(feature, "transcript,exon"):
		return genome.FeatureLevelsTranscriptAndExon
	case strings.Contains(feature, "gene"):
		return genome.FeatureLevelsGene
	case strings.Contains(feature, "transcript"):
		return genome.FeatureLevelsTranscript
	case strings.Contains(feature, "exon"):
		return genome.FeatureLevelsExon
	default:
		return genome.FeatureLevelsAll
	}

}

// Parse the standard query parameters for gene routes.
// param is the name of the URL parameter to use for the assembly or id.
func parseQuery(c *gin.Context, param string) (*GeneQuery, error) {

	id, err := webquery.LowerCaseParam(c, param)
	if err != nil {
		return nil, err
	}

	if id == "" {
		return nil, errors.New(param + " id cannot be empty")
	}

	id, err = genome.NormalizeAssembly(id)
	if err != nil {
		return nil, err
	}

	// // check if assembly is valid
	// if _, ok := genomeNormMap[assembly]; !ok {
	// 	return nil, fmt.Errorf("invalid assembly: %s", assembly)
	// }

	// // change assembly to normalized form
	// assembly = genomeNormMap[assembly]

	//dbFile := genomeToFileMap[assembly]

	featureTypes := ParseFeatureTypes(c)

	// print full url
	log.Debug().Msgf("Full URL: %s", c.Request.URL.String())
	log.Debug().Msgf("Feature: %s", featureTypes)

	format := c.Query("format")

	// force it to be either "json" or "msgpack"
	if format != "msgpack" {
		format = "json"
	}

	log.Debug().Msgf("Format: %s", format)

	// switch c.Query("feature") {
	// case "exon":
	// 	feature = genome.ExonLevel
	// case "transcript":
	// 	feature = genome.TranscriptLevel
	// default:
	// 	feature = genome.GeneLevel
	// }

	canonical := strings.HasPrefix(strings.ToLower(c.Query("canonical")), "t")

	biotype := ParseBiotype(c)

	promoterRegion := ParsePromoterRegion(c)

	db, err := genomedb.Instance().GtfFromId(id)

	if err != nil {
		return nil, fmt.Errorf("unable to open database for assembly %s %s", id, err)
	}

	return &GeneQuery{
			Id: id,
			//Assembly:  id,
			Biotype:      biotype,
			Database:     db,
			FeatureTypes: featureTypes,
			Canonical:    canonical,
			Promoter:     promoterRegion,
			Format:       format,
		},
		nil
}

func GtfsRoute(c *gin.Context) {
	infos, err := genomedb.Instance().Gtfs()

	if err != nil {
		c.Error(err)
		return
	}

	web.MakeDataResp(c, "", infos)
}

func OverlappingGenesRoute(c *gin.Context) {
	locations, err := dnaroutes.ParseLocationsFromPost(c, MaxAnnotations) // dnaroutes.ParseLocationsFromPost(c)

	if err != nil {
		c.Error(err)
		return
	}

	query, err := parseQuery(c, "id")

	if err != nil {
		c.Error(err)
		return
	}

	if len(locations) == 0 {
		web.BadReqResp(c, ErrLocationCannotBeEmpty)
	}

	ret := make([]*GenesResp, 0, len(locations))

	for _, location := range locations {
		features, err := query.Database.OverlappingGenes(location,
			query.FeatureTypes,
			query.Promoter,
			query.Canonical,
			false,
			query.Biotype)

		if err != nil {
			c.Error(err)
			return
		}

		ret = append(ret, &GenesResp{Location: location, Features: features})
	}

	log.Debug().Msgf("Format: %s", query.Format)

	if query.Format == "msgpack" {
		web.MakeMsgpackResp(c, "", &ret)
	} else {
		// usually default to JSON response
		web.MakeDataResp(c, "", &ret)
	}

	// web.MakeDataResp(c, "", &ret)
}

// Search for genes, but slightly slower lookup since assembly must
// be resolved into a specific database.
func SearchForGenesByAssemblyRoute(c *gin.Context) {
	search := c.Query("q") // dnaroutes.ParseLocationsFromPost(c)

	if search == "" {
		web.BadReqResp(c, ErrSearchTooShort)
		return
	}

	//fuzzyMode := c.Query("mode") == "fuzzy"

	n := web.ParseN(c, 20)

	query, err := parseQuery(c, "assembly")

	if err != nil {
		c.Error(err)
		return
	}

	canonical := strings.HasPrefix(strings.ToLower(c.Query("canonical")), "t")

	features, _ := query.Database.SearchByName(search,
		query.FeatureTypes,
		canonical,
		int16(n))

	// if err != nil {
	// 	return web.ErrorReq(err)
	// }

	web.MakeDataResp(c, "", &features)
}

// Search for genes using a specific gtf database. Preferable
// as slightly faster lookup.
func GeneSearchRoute(c *gin.Context) {

	search := c.Query("q")

	if search == "" {
		web.BadReqResp(c, ErrSearchTooShort)
		return
	}

	n := web.ParseN(c, 20)

	query, err := parseQuery(c, "id")

	if err != nil {
		c.Error(err)
		return
	}

	canonical := strings.HasPrefix(strings.ToLower(c.Query("canonical")), "t")

	features, _ := query.Database.SearchByName(search,
		query.FeatureTypes,
		canonical,
		int16(n))

	// if err != nil {
	// 	return web.ErrorReq(err)
	// }

	web.MakeDataResp(c, "", &features)
}

// func WithinGenesRoute(c *gin.Context) {
// 	locations, err := dnaroutes.ParseLocationsFromPost(c, MaxAnnotations) // dnaroutes.ParseLocationsFromPost(c)

// 	if err != nil {
// 		c.Error(err)
// 		return
// 	}

// 	query, err := parseQuery(c, "assembly")

// 	if err != nil {
// 		c.Error(err)
// 		return
// 	}

// 	data := make([]*genome.GenomicSearchResults, len(locations))

// 	for li, location := range locations {
// 		genes, err := query.Db.WithinGenes(location, query.Feature, query.Promoter)

// 		if err != nil {
// 			c.Error(err)
// 			return
// 		}

// 		data[li] = genes
// 	}

// 	web.MakeDataResp(c, "", &data)
// }

// Find the n closest genes to a location
func ClosestGeneRoute(c *gin.Context) {
	locations, err := dnaroutes.ParseLocationsFromPost(c, MaxAnnotations)

	if err != nil {
		c.Error(err)
		return
	}

	query, err := parseQuery(c, "assembly")

	if err != nil {
		c.Error(err)
		return
	}

	closestN := max(web.ParseNumParam(c, "closest", DefaultClosestN), MaxClosestN)

	useOfficialGenes := web.ParseBoolParam(c, "use_official", true)

	data := make([]*genome.GenomicSearchResults, len(locations))

	for li, location := range locations {
		genes, err := query.Database.ClosestGenes(location,
			query.Promoter,
			int8(closestN),
			useOfficialGenes)

		if err != nil {
			c.Error(err)
			return
		}

		data[li] = &genome.GenomicSearchResults{Location: location, Type: genome.FeatureTypeGene, Features: genes}
	}

	web.MakeDataResp(c, "", &data)
}

func ParseBiotype(c *gin.Context) string {
	geneType := c.Query("type")

	// user can specify gene type in query string, but we sanitize it
	switch {
	case strings.Contains(geneType, "protein"):
		return "protein_coding"
	default:
		return ""
	}
}

func ParsePromoterRegion(c *gin.Context) *dna.PromoterRegion {

	v := c.Query("promoter")

	if v == "" {
		return dna.DefaultPromoterRegion()
	}

	tokens := strings.Split(v, ",")

	s, err := strconv.Atoi(tokens[0])

	if err != nil {
		return dna.DefaultPromoterRegion()
	}

	e, err := strconv.Atoi(tokens[1])

	if err != nil {
		return dna.DefaultPromoterRegion()
	}

	return dna.NewPromoterRegion(s, e)
}

func AnnotateRoute(c *gin.Context) {
	locations, err := dnaroutes.ParseLocationsFromPost(c, MaxAnnotations)

	if err != nil {
		c.Error(err)
		return
	}

	query, err := parseQuery(c, "id")

	if err != nil {
		c.Error(err)
		return
	}

	// default to using official gene symbols for annotation, but can be turned off with query param
	useOfficialGenes := web.ParseBoolParam(c, "use_official", true)

	closestN := web.ParseNumParam(c, "closest", DefaultClosestN)

	tssRegion := ParsePromoterRegion(c)

	output := web.ParseOutput(c)

	annotationDb := genome.NewGtfAnnotateDb(query.Database, tssRegion, int8(closestN), useOfficialGenes)

	data := make([]*genome.GeneAnnotation, len(locations))

	for li, location := range locations {
		annotations, err := annotationDb.Annotate(location, query.FeatureTypes)

		if err != nil {
			log.Error().Msgf("Error annotating location %s: %v", location, err)
			c.Error(err)
			return
		}

		data[li] = annotations
	}

	if output == "text" {
		tsv, err := MakeGeneTable(data, tssRegion)

		if err != nil {
			c.Error(err)
			return
		}

		c.String(http.StatusOK, tsv)
	} else {
		web.MakeDataResp(c, "", &data)
	}
}

func MakeGeneTable(
	data []*genome.GeneAnnotation,
	ts *dna.PromoterRegion,
) (string, error) {
	var buffer bytes.Buffer
	wtr := csv.NewWriter(&buffer)
	wtr.Comma = '\t'

	closestN := len(data[0].ClosestGenes)

	headers := make([]string, 5+4*closestN)

	headers[0] = "Location"
	headers[1] = "Gene Id"
	headers[2] = "Gene Symbol"
	headers[3] = fmt.Sprintf(
		"Relative To Gene (prom=-%d/+%dkb)",
		ts.FivePrime()/1000,
		ts.ThreePrime()/1000)
	headers[4] = "TSS Distance"
	//headers[5] = "Gene Location"

	idx := 6
	for i := 1; i <= closestN; i++ {
		headers[idx] = fmt.Sprintf("#%d Closest Id", i)
		headers[idx] = fmt.Sprintf("#%d Closest Gene Symbols", i)
		headers[idx] = fmt.Sprintf(
			"#%d Relative To Closet Gene (prom=-%d/+%dkb)",
			i,
			ts.FivePrime()/1000,
			ts.ThreePrime()/1000)
		headers[idx] = fmt.Sprintf("#%d TSS Closest Distance", i)
		headers[idx] = fmt.Sprintf("#%d Gene Location", i)
	}

	err := wtr.Write(headers)

	if err != nil {
		return "", err
	}

	for _, annotation := range data {
		n := len(annotation.WithinGenes)
		geneIds := make([]string, n)
		geneNames := make([]string, n)
		promLabels := make([]string, n)
		tssDists := make([]string, n)

		for i, gene := range annotation.WithinGenes {
			geneIds[i] = gene.GeneId
			geneNames[i] = gene.Symbol
			promLabels[i] = gene.Label
			tssDists[i] = strconv.Itoa(gene.TssDist)

		}

		row := []string{annotation.Location.String(),
			strings.Join(geneIds, genome.FeatureSeparator),
			strings.Join(geneNames, genome.FeatureSeparator),
			strings.Join(promLabels, genome.FeatureSeparator),
			strings.Join(tssDists, genome.FeatureSeparator)}

		for _, closestGene := range annotation.ClosestGenes {
			row = append(row, closestGene.GeneId)
			row = append(row, genome.GeneWithStrandLabel(closestGene.Symbol, closestGene.Strand))
			row = append(row, closestGene.Label)
			row = append(row, strconv.Itoa(closestGene.TssDist))
			//row = append(row, closestGene.Location.String())
		}

		err := wtr.Write(row)

		if err != nil {
			return "", err
		}
	}

	wtr.Flush()

	return buffer.String(), nil
}
