import unittest
from publication_date_qc import normalize,parse_date,relation

def d(y,m=None,day=None,kind="journal_issue",**kw):
    return dict(kind=kind,year=y,month=m,day=day,attributes={"DateType":"Electronic"} if kind=="article_date" else {},**kw)
class DateTests(unittest.TestCase):
    def test_leap_day(self):self.assertEqual(parse_date(d("2024","Feb","29"))[0],"2024-02-29")
    def test_invalid_day(self):self.assertIsNone(parse_date(d("2023","Feb","29")))
    def test_year_precision(self):self.assertEqual(parse_date(d("2024")),("2024","2024-01-01","2024-12-31","YEAR"))
    def test_month_precision(self):self.assertEqual(parse_date(d("2024","Apr")),("2024-04","2024-04-01","2024-04-30","MONTH"))
    def test_medline_range(self):self.assertEqual(parse_date(d(None,medline_date="2022 Mar-Apr 01"))[3],"MONTH_RANGE")
    def test_season_range(self):self.assertEqual(parse_date(d("2024",season="Jan-Dec"))[3],"MONTH_RANGE")
    def test_future_issue_online(self):self.assertEqual(normalize([d("2027","Jan"),d("2026","Oct","12","article_date")])[-1],"IN_SCOPE_ELECTRONIC")
    def test_prior_issue_conflict(self):self.assertEqual(normalize([d("2019"),d("2020","Jan","24","article_date")])[-1],"HOLD_BOUNDARY_CONFLICT")
    def test_cutoff(self):self.assertEqual(normalize([d("2026")])[-1],"HOLD_DATE_BOUNDARY")
    def test_future(self):self.assertEqual(normalize([d("2026","Dec")])[-1],"OUT_OF_SCOPE_AFTER")
    def test_history_excluded(self):self.assertEqual(normalize([d("2026","Oct",kind="history")])[-1],"HOLD_DATE_UNKNOWN")
    def test_duplicate(self):self.assertEqual(normalize([d("2025"),d("2025")])[-1],"HOLD_DATE_UNPARSED_OR_MULTIPLE")
    def test_invalid_electronic(self):self.assertEqual(normalize([d("2025"),d("2025","Feb","30","article_date")])[-1],"HOLD_DATE_UNPARSED_OR_MULTIPLE")
if __name__=="__main__":unittest.main()
